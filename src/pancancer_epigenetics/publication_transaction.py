"""Registry-last, single-writer publication. Callers hold the registry lock."""

import hashlib
import json
import os
from contextlib import ExitStack
from pathlib import Path
from shutil import copyfile
from uuid import uuid4

from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard


def identity(path):
    if path.resolve() != path or path.is_symlink():
        raise ValueError(f"Noncanonical transaction path: {path}")
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return [stat.st_dev, stat.st_ino, stat.st_size, calculate_sha256(path)]


def sync(path):
    with path.open("r+b") as stream:
        os.fsync(stream.fileno())


def encoded(state):
    payload = json.dumps(state, sort_keys=True, allow_nan=False).encode()
    return hashlib.sha256(payload).hexdigest().encode() + b"\n" + payload


def require_journal(journal, expected):
    with read_guard(journal) as stream:
        if stream.read() != expected:
            raise ValueError("Changed publication journal")


def persist(journal, state):
    temp = journal.with_name(f".{uuid4().hex}.tmp")
    with temp.open("xb") as stream:
        stream.write(encoded(state))
        stream.flush()
        os.fsync(stream.fileno())
    temp.replace(journal)
    sync(journal)
    require_journal(journal, encoded(state))


def prepare(journal, root, registry, candidates, expected, *, retain=()):
    if (
        journal.exists()
        or list(candidates)[-1] != registry
        or candidates.keys() != expected.keys()
    ):
        raise ValueError("Pending or incomplete publication")
    token = uuid4().hex
    rows = []
    for final, candidate in candidates.items():
        candidate = candidate.absolute()
        if not final.is_relative_to(root) or not candidate.is_relative_to(root):
            raise ValueError("Outside publication root")
        sync(candidate)
        new = identity(candidate)
        if (
            new is None
            or new[-1] != expected[final]
            or new[0] != final.parent.stat().st_dev
        ):
            raise ValueError(f"Invalid staged identity or volume: {final}")
        backup = final.with_name(f".{token}-{len(rows)}.bak")
        if identity(backup) is not None:
            raise ValueError("Occupied backup path")
        old = identity(final)
        if final in retain:
            if not old or old[2:] != new[2:]:
                raise ValueError("Retained destination differs")
            new = old
        rows.append(
            dict(
                final=str(final),
                candidate=str(candidate),
                backup=str(backup),
                original=old,
                old=old,
                new=new,
            )
        )
    state = dict(
        version=2,
        transaction=token,
        owner=os.getpid(),
        lock=str(registry),
        phase="prepared",
        files=rows,
    )
    persist(journal, state)
    return state


def promote(source, target, displaced):
    """Keep the actual displaced file until reconciliation, including races."""
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes

        replace = ctypes.WinDLL("kernel32", use_last_error=True).ReplaceFileW
        replace.argtypes = [wintypes.LPCWSTR] * 3 + [wintypes.DWORD, ctypes.c_void_p, ctypes.c_void_p]
        replace.restype = wintypes.BOOL
        if not replace(str(target), str(source), str(displaced), 0, None, None):
            raise ctypes.WinError(ctypes.get_last_error())
    else:
        os.link(target, displaced)
        source.replace(target)


def exchange(row, source, target, rollback=False):
    expected = row["new" if rollback else "old"]
    incoming = row["saved" if rollback else "new"]
    displaced = Path(row["backup"] + (".undo" if rollback else ".prior"))
    if identity(displaced) is not None or identity(target) != expected or identity(source) != incoming:
        raise ValueError("Changed transaction member")
    promote(source, target, displaced)
    if identity(displaced) != expected or identity(target) != incoming:
        raise ValueError("Foreign bytes at replacement")


def check_displaced(rows):
    for row in rows:
        for suffix, side in ((".prior", "old"), (".undo", "new")):
            path = Path(row["backup"] + suffix)
            actual = identity(path)
            if actual is not None:
                if actual != row.get("original" if side == "old" else side, row[side]):
                    raise ValueError("Foreign displaced file retained for reconciliation")
                yield path


def publish(journal, state, before_registry, validate):
    rows = state["files"]
    prepared = encoded(state)
    require_journal(journal, prepared)
    for row in rows:
        final, backup = Path(row["final"]), Path(row["backup"])
        if row["old"] is not None and row["old"] != row["new"]:
            if identity(final) != row["old"]:
                raise ValueError(f"Changed before backup: {final}")
            with backup.open("xb"):
                pass
            with read_guard(final):
                copyfile(final, backup)
            sync(backup)
            row["saved"] = identity(backup)
            if row["saved"][2:] != row["old"][2:]:
                raise ValueError(f"Invalid backup: {backup}")
    require_journal(journal, prepared)
    state["phase"] = "replacing"
    persist(journal, state)
    for row in rows:
        final, source = Path(row["final"]), Path(row["candidate"])
        if row is rows[-1]:
            verify(rows[:-1], "new")
            before_registry()
        if row["old"] == row["new"]:
            continue
        if identity(source) != row["new"] or identity(final) != row["old"]:
            raise ValueError(f"Foreign change during publication: {final}")
        if row["old"] is None:
            # Windows rename fails if a foreign destination appeared.
            if os.name == "nt":
                source.rename(final)
            else:
                os.link(source, final)
                source.unlink()
        else:
            exchange(row, source, final)
        if identity(final) != row["new"]:
            raise ValueError("Foreign promotion")
        sync(final)
    with ExitStack() as guards:
        for row in rows:
            guards.enter_context(read_guard(Path(row["final"])))
        validate()
        verify(rows, "new")
        list(check_displaced(rows))
        require_journal(journal, encoded(state))
        state["phase"] = "committed"
        persist(journal, state)


def verify(rows, side):
    for row in rows:
        if identity(Path(row["final"])) != row[side]:
            raise ValueError(f"Unverified {side} destination: {row['final']}")


def recover(journal, root, registry, *, destinations=None):
    if not journal.exists():
        return
    with read_guard(journal) as stream:
        checksum, payload = stream.read().split(b"\n", 1)
    if hashlib.sha256(payload).hexdigest().encode() != checksum:
        raise ValueError("Corrupt publication journal")
    state = json.loads(payload)
    rows = state["files"]
    paths = [Path(row["final"]) for row in rows]
    if (
        state["version"] != 2
        or state["lock"] != str(registry)
        or paths[-1] != registry
        or len(paths) != len(set(paths))
        or destinations is not None
        and set(paths[:-1]) != set(destinations)
        or state["phase"] not in {"prepared", "replacing", "committed", "restored"}
    ):
        raise ValueError("Invalid publication scope")
    side = "new" if state["phase"] == "committed" else "old"
    restore = []
    for index, (path, row) in enumerate(zip(paths, rows)):
        backup = Path(row["backup"])
        if not path.is_relative_to(root) or backup != path.with_name(
            f".{state['transaction']}-{index}.bak"
        ):
            raise ValueError("Invalid recovery path")
        actual = identity(path)
        if state["phase"] == "replacing" and actual and actual == row.get("saved"):
            if actual[2:] != row["old"][2:]:
                raise ValueError("Invalid restored destination")
            row["old"] = actual
        if actual == row[side]:
            continue
        if state["phase"] != "replacing" or actual != row["new"]:
            raise ValueError(f"Blocked by foreign or missing destination: {path}")
        if row["old"] is not None:
            saved = identity(backup)
            if saved is None or saved != row["saved"] or saved[2:] != row["old"][2:]:
                raise ValueError(f"Recovery backup missing or damaged: {backup}")
        restore.append(row)
    list(check_displaced(rows))
    for row in restore:
        path = Path(row["final"])
        if identity(path) != row["new"]:
            raise ValueError(f"Foreign change: {path}")
        if row["old"] is None:
            removed = Path(row["backup"] + ".undo")
            if identity(removed) is not None:
                raise ValueError("Occupied quarantine")
            path.rename(removed)
            if identity(removed) != row["new"]:
                raise ValueError("Changed removed destination")
        else:
            backup = Path(row["backup"])
            if identity(backup) != row["saved"]:
                raise ValueError("Backup changed")
            exchange(row, backup, path, rollback=True)
            row["old"] = row["saved"]
            persist(journal, state)
    verify(rows, side)
    if side == "old":
        state["phase"] = "restored"
        persist(journal, state)
    for row in rows:
        backup = Path(row["backup"])
        saved = identity(backup)
        if saved is not None:
            if saved != row.get("saved"):
                raise ValueError("Unverified backup retained for reconciliation")
            backup.unlink()
    for displaced in check_displaced(rows):
        displaced.unlink()
    with ExitStack() as guards:
        for row in rows:
            if row[side] is not None:
                guards.enter_context(read_guard(Path(row["final"])))
        verify(rows, side)
        require_journal(journal, encoded(state))
        journal.unlink()
