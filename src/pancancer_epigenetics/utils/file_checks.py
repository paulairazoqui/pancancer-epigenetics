"""Reusable file-level checks and provenance utilities."""

import hashlib
import os
from contextlib import contextmanager
from pathlib import Path
from stat import S_ISREG


@contextmanager
def read_guard(path):
    """Deny write/delete sharing for the lifetime of a Windows read lease."""
    path = Path(path)
    if path.is_symlink() or not S_ISREG(path.stat().st_mode):
        raise ValueError(f"Expected regular file: {path}")
    if os.name == "nt":
        import _winapi
        import msvcrt

        handle = _winapi.CreateFile(str(path), 0x80000000, 1, 0, 3, 0x80, 0)
        try:
            fd = msvcrt.open_osfhandle(handle, os.O_RDONLY | os.O_BINARY)
        except BaseException:
            _winapi.CloseHandle(handle)
            raise
        stream = os.fdopen(fd, "rb")
    else:
        stream = path.open("rb")
    with stream:
        before = os.fstat(stream.fileno())
        yield stream
        for after in (os.fstat(stream.fileno()), path.stat()):
            if not os.path.samestat(before, after) or (
                before.st_size,
                before.st_mtime_ns,
                before.st_ctime_ns,
            ) != (after.st_size, after.st_mtime_ns, after.st_ctime_ns):
                raise ValueError(f"File changed while hashing or in use: {path}")


@contextmanager
def lease(path):
    """Keep a Win32 handle, without spending one CRT descriptor per payload."""
    if os.name != "nt":
        raise RuntimeError("Execution requires Windows deny-write sharing")
    import _winapi

    handle = _winapi.CreateFile(str(path), 0x80000000, 1, 0, 3, 0x80, 0)
    try:
        yield
    finally:
        _winapi.CloseHandle(handle)


def calculate_sha256(file_path: Path, chunk_size: int = 1024 * 1024) -> str:
    if chunk_size <= 0:
        raise ValueError("Invalid chunk size")
    with read_guard(file_path) as handle:
        sha256 = hashlib.sha256()
        while chunk := handle.read(chunk_size):
            sha256.update(chunk)
        if handle.tell() != os.fstat(handle.fileno()).st_size:
            raise ValueError(f"Incomplete read: {file_path}")
        return sha256.hexdigest()


def get_file_size_mb(file_path: Path) -> float:
    """Return file size in megabytes."""
    return Path(file_path).stat().st_size / 1024**2


def to_project_relative_posix_path(path: Path, project_root: Path) -> str:
    """Return a project-relative path using POSIX separators."""
    return Path(path).relative_to(Path(project_root)).as_posix()
