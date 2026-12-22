"""Linked continuation. Only isolated snapshots, owner-provided pins and separate ledgers."""
from contextlib import contextmanager
from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path

from . import run_policy as policy, prefix_review, runtime_identity
from .current_evidence import identity, encode
from .execution_runner import Runner, read_json, write_json, calculate_sha256
from .utils.file_checks import read_guard


@contextmanager
def exclusive(path):
    """Process lifetime lock. The file stays on disk after release."""
    with path.open("a+b") as f:
        f.seek(0)
        if os.name=="nt":
            import msvcrt
            msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield


def append(path, record):
    with path.open("xb") as f:
        f.write(encode(record))
        f.flush()
        os.fsync(f.fileno())


def inventory(r):
    return dict(implementation=runtime_identity.implementation(r.root,r.fingerprint),
                method=runtime_identity.methods(r.root,r.fingerprint))


def changes(a,b):
    return {kind:{p:[a[kind].get(p),b[kind].get(p)]
                  for p in sorted(set(a[kind])|set(b[kind]))
                  if a[kind].get(p)!=b[kind].get(p)} for kind in a}


def isolated(path):
    p = Path(path).absolute()
    if p.resolve()!=p or ".." in Path(path).parts or any(s.casefold().startswith("onedrive") for s in p.parts):
        raise ValueError("Use an isolated snapshot only")
    return p


class Epoch(Runner):
    """The original state remains external. Inherited rows retain original policy pointers."""
    inherited = ()
    writing = False

    def save(self):
        if not self.writing:
            raise PermissionError("No epoch lock")
        self.authority()
        self.verify_inheritance()
        # Only the controller commits. A torn append fails closed, never becomes a checkpoint.
        entry = dict(sequence=self.position, previous=self.tip, link=self.link_pin,
                     state=identity(self.state))
        name = f"{self.position:08}.json"
        append(self.directory/"ledger"/name,entry)
        super().save()
        self.tip = identity(entry)
        append(self.witness/name,dict(head=self.tip, sequence=self.position))
        self.position += 1

    def validate_chain(self):
        ledger = self.directory/"ledger"
        paths = sorted(ledger.iterdir())
        if not paths or [p.name for p in paths]!=sorted(p.name for p in self.witness.iterdir()):
            raise ValueError("Missing high-water evidence")
        tip = self.link_pin
        for i,p in enumerate(paths):
            row = read_json(p)
            if (p.name!=f"{i:08}.json" or row["previous"]!=tip or row["sequence"]!=i
                    or row["link"]!=self.link_pin or calculate_sha256(p)!=identity(row)):
                raise ValueError("Corrupt ledger")
            tip = identity(row)
            if read_json(self.witness/p.name)!=dict(head=tip,sequence=i):
                raise ValueError("Epoch rollback")
        if row["state"]!=identity(read_json(self.record)) or row["state"]!=identity(self.state):
            raise ValueError("State rollback or incomplete commit")
        self.position,self.tip=len(paths),tip

    def inspect_accepted(self):
        self.validate_chain()
        self.verify_inheritance()
        return super().inspect_accepted()

    def authority(self):
        if (calculate_sha256(self.link_path)!=self.link_pin or self.link_path.with_suffix(".revoked").exists()
                or (os.name!="nt" and calculate_sha256(self.old.record)!=self.link["state"])
                or policy.read_policy(self.old.directory,self.old.policy_pin)!=read_json(self.old.directory/"authorization.json")
                or policy.read_policy(self.directory,self.policy_pin)!=self.new_policy):
            raise PermissionError("Revoked, changed or foreign continuation")

    def verify_inheritance(self):
        if self.inherited:
            if self.state.get("continuation")!=self.link_pin:
                raise PermissionError("Wrong epoch")
            for n in self.inherited:
                if self.state["notebooks"][n]!=self.old.state["notebooks"][n]:
                    raise ValueError("Changed inherited evidence")

    def audit(self):
        self.authority()
        if self.new_policy.get("authority_source"):
            if (self.link.get("relocated_src")!=str(self.root/"src")
                    or self.link.get("authority_source")!=self.new_policy["authority_source"]
                    or self.old.root!=Path(self.new_policy["predecessor_directory"]).parents[3]):
                raise PermissionError("Unbound archive relocation")
        origin=prefix_review.inspect(self.old,"205",self.link["state"])
        if identity(origin)!=self.link["from"] or not origin["prefix"]:
            raise ValueError("Incompatible predecessor chain")
        self.inherited=tuple(origin["prefix"])
        self.verify_inheritance()
        old,new=inventory(self.old),inventory(self)
        delta=changes(old,new)
        if (self.link["diff"]!=delta or identity(old)!=self.link["old_inventory"]
                or identity(new)!=self.link["new_inventory"]):
            raise PermissionError("Unreviewed effective files")
        artifacts,raw=self.registries()
        graph=self.graph(artifacts)
        original=self.old.graph(self.old.registries()[0])
        preparations={}
        for n in self.inherited:
            prior=self.state["notebooks"][n]["attempts"][0]
            if (self.paths[n]!=self.old.paths[n] or self.spec(n)!=self.old.spec(n)
                    or (int(n) in self.plan["reviews"])!=(int(n) in self.old.plan["reviews"])
                    or graph[n]!=original[n] or self.outputs(n,graph,prior)!=prior["result"]):
                raise ValueError("Changed prefix dependency or output")
            _,current=self.prepare(n,graph,artifacts,raw)
            preparations[n]=prior["accepted"],current
        proposal=dict(run=self.directory.name, order=self.order, policy=self.policy_pin,
                      scope=dict(raw=self.new_policy["scope"]["raw"],policy_parent=self.old.policy_pin))
        prefix_review.plan(origin,proposal,self.link,self.link_pin,preparations)

    def run(self,**kw):
        if not self.writing:
            raise PermissionError("Use locked continuation")
        self.validate_chain()
        self.audit()
        result = super().run(**kw)
        self.validate_chain()
        return result

    def attach(self,old,link_path,pin,witness,successor_pin,*,create=False):
        if not self.writing:
            raise PermissionError("No epoch lock")
        self.old=old
        self.link_path=isolated(link_path)
        self.link_pin=pin
        self.witness=isolated(witness)
        self.link=read_json(self.link_path)
        if (calculate_sha256(self.link_path)!=pin or identity(self.link)!=pin
                or self.link["directory"]!=str(self.directory)
                or self.link["root"]!=str(self.root) or self.link["witness"]!=str(self.witness)
                or old.directory.name!=self.directory.name or old.root==self.root
                or old.directory==self.directory or successor_pin==old.policy_pin
                or self.witness.is_relative_to(self.directory)
                or self.directory.is_relative_to(self.witness)
                or self.link["predecessor"]!=old.policy_pin or self.link["successor"]!=successor_pin):
            raise PermissionError("Wrong linked authority "+str(dict(
                file=calculate_sha256(self.link_path)==pin, body=identity(self.link)==pin,
                directory=self.link["directory"]==str(self.directory), root=self.link["root"]==str(self.root),
                witness=self.link["witness"]==str(self.witness), predecessor=self.link["predecessor"]==old.policy_pin,
                successor=self.link["successor"]==successor_pin)))
        self.new_policy=policy.bind(self,successor_pin)
        if (self.new_policy.get("predecessor")!=old.policy_pin
                or self.new_policy["predecessor_directory"]!=str(old.directory.resolve())):
            raise PermissionError("Foreign successor")
        self.authority()
        if create:
            if self.directory.exists() or self.witness.exists():
                raise FileExistsError("Registered epoch")
            # Assemble in memory and verify both roots before creating any new ledger.
            from .execution_runner import digest, now
            rows={n:dict(path=self.paths[n],state="PENDING",attempts=[]) for n in self.order}
            for n in self.order[:self.order.index("205")]:
                rows[n]=deepcopy(old.state["notebooks"][n])
            self.state=dict(schema_version=1,run_id=self.directory.name,created=now(),plan=digest(self.plan),
                            policy=successor_pin,approvals={},approval_history=[],notebooks=rows,continuation=pin)
            self.audit()
            self.witness.mkdir()
            self.directory.mkdir()
            (self.directory/"ledger").mkdir()
            write_json(self.directory/"configuration.json",self.plan)
            write_json(self.directory/"authorization.json",self.new_policy)
            self.position,self.tip=0,pin
            self.save()
        else:
            self.open()
            self.validate_chain()
            self.audit()


@contextmanager
def linked(old,new,link_path,pin,witness,successor_pin,*,create=False):
    for path in (old.root,old.directory,new.root,new.directory,link_path,witness):
        isolated(path)
    if (new.directory.is_relative_to(old.directory) or new.directory.is_relative_to(old.root)
            or new.root.is_relative_to(old.root) or Path(witness).is_relative_to(old.root)
            or Path(witness).is_relative_to(old.directory)):
        raise ValueError("Overlapping predecessor scope")
    with exclusive(new.directory.with_suffix(".writer")),read_guard(old.record),read_guard(link_path):
        new.writing=True
        try:
            new.attach(old,link_path,pin,witness,successor_pin,create=create)
            yield new
        finally:
            new.writing=False

