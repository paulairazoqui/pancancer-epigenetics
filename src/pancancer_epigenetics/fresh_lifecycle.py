"""Per-run checkpoint pins, explicit restart and conservative cleanup."""
from pathlib import Path
import os, json, re, subprocess, shutil
from . import execution_runner as e, current_evidence as ev, run_policy as rp
from .fresh_resources import local, require, AREA
from .continuation import append

_session=None
BASE=Path("data/processed/perturbational_hypotheses/.701-state")
FILES=("primary.npz","competitive.npz")


def mount(path,args):
    global _session
    r,a=e.active_attempt(*args)
    require(path.parent==r.root/BASE and re.fullmatch("[0-9a-f]{64}",path.name),"Foreign state directory")
    local(r.root,path.relative_to(r.root))
    signature=dict(run=r.directory.name,scenario=r.state["scenario"],policy=r.policy_pin,
                   preparation=ev.identity(a["prepared"]),state=path.name)
    marker=path/"fresh.json"
    if not marker.exists():
        require(not any(path.iterdir()),"Unbound existing checkpoints")
        append(marker,signature)
    require(e.read_json(marker)==signature,"Changed checkpoint context")
    for name in FILES:
        f=path/name
        pin=path/(name+".pin")
        intent=path/(name+".next")
        if intent.exists():
            record=e.read_json(intent)
            require(record["context"]==signature and record["path"]==name,"Foreign checkpoint intent")
            if f.exists() and e.calculate_sha256(f)==record["sha256"]:intent.replace(pin)
            elif not f.exists() or (pin.exists() and e.calculate_sha256(f)==e.read_json(pin)["sha256"]):
                intent.unlink()
            else:raise ValueError("Corrupted checkpoint commit")
        if f.exists() or pin.exists():
            require(f.is_file() and pin.is_file() and e.read_json(pin)["context"]==signature
                    and e.read_json(pin)["sha256"]==e.calculate_sha256(f),"Uncommitted checkpoint")
    _session=(path,signature,r.directory/a["id"])


def checkpoint(path,key,boundary,staged=None):
    if not _session:return
    home,signature,attempt=_session
    if path.parent!=home or path.name not in FILES:return
    info=dict(context=signature,identity=key,boundary=boundary,sha256=e.calculate_sha256(staged or path),
              path=path.name,at=e.now())
    intent=home/(path.name+".next")
    if staged:
        e.write_json(intent,info)
        return
    require(e.read_json(intent)["sha256"]==info["sha256"],"Torn checkpoint")
    intent.replace(home/(path.name+".pin"))
    e.write_json(attempt/"checkpoint.json",info)


def paths(r,n):
    row=r.state["notebooks"][n]
    if row["state"]!="VALIDATED" or n!="701":return {}
    a,=row["attempts"]
    receipt=r.directory/a["id"]/"completed.json"
    require(e.calculate_sha256(receipt)==a["completion_sha256"] and
            e.read_json(receipt)["closure"]==e.calculate_sha256(r.directory/a["closure"]),"Missing closure")
    entries=[Path(k) for k in a["extra_paths"] if Path(k).name=="report.json"]
    report,=entries
    require(len(report.parts)==8 and report.parts[:4]==BASE.parts and
            report.parts[5]=="calibration" and report.parts[6].startswith("run-"),"Unexpected cache location")
    parent=local(r.root,report.parent.parent.parent)
    signature=e.read_json(parent/"fresh.json")
    require(signature==dict(run=r.directory.name,scenario=r.state["scenario"],policy=r.policy_pin,
             preparation=ev.identity(a["prepared"]),state=parent.name),"Checkpoint ownership changed")
    result={}
    for name in FILES:
        pin=parent/(name+".pin")
        if pin.is_file():
            data=e.read_json(pin)
            require(data["context"]==signature,"Checkpoint scope")
            result[parent/name]=data["sha256"]
    cache=r.root/report.parent/"bing.npy"
    if cache.is_file():
        from .phase7_connectivity import verify_cache
        data=e.read_json(cache.with_suffix(".json"))
        matrix=verify_cache(cache,data["identity"],tuple(data["shape"]),data["dtype"])
        matrix._mmap.close()
        result[cache]=data["sha256"]
    return result


def retire(r,n):
    """No deletion before acceptance. Keep calibration evidence and every signed consumer file."""
    if r.state["notebooks"][n]["state"]!="VALIDATED":return
    row=r.state["notebooks"][n]
    attempt=row["attempts"][-1]["id"]
    if attempt in r.state.get("retired",{}):return
    a=row["attempts"][-1]
    index=r.directory/("retire-"+attempt+".json")
    candidates=paths(r,n)|residues(r,n,a)
    if not candidates and not index.exists():return
    receipt=r.directory/attempt/"completed.json"
    require(e.calculate_sha256(receipt)==a["completion_sha256"] and
            e.read_json(receipt)["closure"]==e.calculate_sha256(r.directory/a["closure"]),"Missing validated closure")
    if not index.exists():
        protected=set(row["result"]["files"])|{v["path"] for v in r.registries()[0].values()}
        protected.update(p for k in r.order for p in r.spec(k).get("inputs",()))
        pending={p.relative_to(r.root).as_posix():h for p,h in candidates.items()}
        require(not set(pending)&protected,"Checkpoint still referenced")
        from .fresh_revision import commit
        commit(index,pending)
    pending=e.read_json(index)
    remaining={p.relative_to(r.root).as_posix():h for p,h in candidates.items() if p.exists()}
    require(remaining=={k:h for k,h in pending.items() if local(r.root,k).exists()},"Changed retirement set")
    for name,h in pending.items():
        rel=Path(name)
        if not local(r.root,name).exists():continue
        require(name in remaining,"Unrecognized temporary file")
        p=local(r.root,name)
        if p.exists():
            local(r.root,name,regular=True)
            require(e.calculate_sha256(p)==h,"Changed checkpoint during retirement")
            p.unlink()
    r.state.setdefault("retired",{})[attempt]=ev.identity(pending)
    r.save()


def interrupt(r,n,ack):
    """Only a declared infrastructure interruption can restart an unconfirmed attempt."""
    row=r.state["notebooks"][n]
    a,=row["attempts"]
    require(row["state"] in ("RUNNING","INTERRUPTED","FAILED") and a["id"]==ack and
            a["policy"]==r.policy_pin,"Wrong interruption authorization")
    directory=r.directory/a["id"]
    require(not (directory/"completed.json").exists() and not (directory/"closure.json").exists(),
            "Completion or ambiguous publication requires native reconciliation")
    kind=e.read_json(directory/"kernel.json") if (directory/"kernel.json").exists() else {}
    require(kind.get("outcome") not in ("cell","ok") and kind.get("response")!="error",
            "A failed computation or completed kernel cannot be retried")
    if row["state"]=="FAILED":
        require(kind.get("outcome")=="kernel","Scientific or unresolved failure")
    require(all(x["attempt"]["id"]!=ack for x in r.state.get("interruptions",[])),"Consumed acknowledgement")
    rp.check(r,n)
    from .phase2_reconstruction import Reconstruction
    from . import publication_transaction as tx
    if r.spec(n).get("reconstruction"):
        journal=Reconstruction.journal_path(r.artifacts,r.paths[n])
        if journal.exists():tx.recover(journal,r.root,r.artifacts)
    if r.spec(n).get("phase7_recovery"):
        from .phase7_publication import recover_publication
        recover_publication(int(n),authorized=True,root=r.root,registry_path=r.artifacts,raw_registry_path=r.raw)
    now=r.prepare_next(n)[1]
    same=now==a["prepared"]
    require(r.registry_identity()==a["registry_before"] and same,
            "Inputs or publication changed during interruption")
    gates={k:v for k,v in r.state["approvals"].items() if k.startswith(n+":")}
    r.state.setdefault("interruptions",[]).append(dict(number=n,scenario=r.state["scenario"],
          attempt=a,acknowledged=ack,approvals=gates,kernel=kind,at=e.now()))
    for k in gates:r.state["approvals"].pop(k)
    r.state["notebooks"][n]=dict(state="PENDING",path=r.paths[n],attempts=[])
    r.save()


def cleanup(root,run,kind,confirm="",archive=None):
    """Remove only enumerated, independently backed-up items. Never walk a deletion tree."""
    require(kind in ("CleanTemp","CleanDerived","CleanHistory"),"Unknown cleanup")
    parent=root/AREA
    require(not (parent/"active-fresh.json").exists(),"An execution is active")
    d=local(root,AREA/run)
    state=e.read_json(d/"state.json")
    require(state["run_id"]==run and state.get("fresh_complete") and
            all(row["state"] in ("VALIDATED","NOT_APPLICABLE") for row in state["notebooks"].values()),
            "Only completed fresh executions are eligible")
    protected=set(subprocess.check_output(["git","-C",str(root),"ls-files","-z"]).decode().casefold().split("\0"))
    items={}
    def add(name,digest,why):
        p=local(root,name)
        if not p.exists():return
        key=p.relative_to(root).as_posix()
        require(key.casefold() not in protected and not p.is_dir() and p.stat().st_nlink==1,
                "Tracked, linked or non-file candidate")
        require(e.calculate_sha256(p)==digest,"File changed "+key)
        items[key]=dict(sha256=digest,bytes=p.stat().st_size,reason=why)
    if kind=="CleanDerived":
        for number,row in state["notebooks"].items():
            result=row.get("result",{})
            if number=="205" and state.get("scenario")=="strict":
                from .fresh_scenarios import view
                from types import SimpleNamespace
                result=view(SimpleNamespace(state=state))
            for name,token in result.get("files",{}).items():
                path=Path(name)
                if path.parts[:2] in (("data","processed"),("data","interim")) and not path.is_relative_to(AREA):
                    add(path,token["sha256"],"Published exchange")
            for v in result.get("registered",{}).values():
                path=Path(v["path"])
                if path.parts[:2] in (("data","processed"),("data","interim")) and not path.is_relative_to(AREA):
                    add(path,v["sha256"],"Authorized derived publication")
        if "205-hg19" in state.get("generated",{}):
            record=d/"generated-205-hg19.json"
            require(e.calculate_sha256(record)==state["generated"]["205-hg19"],"Changed annotation proof")
            from .annotation_publication import members
            proof=e.read_json(record)
            files=members(root,"205-hg19")
            for path in files[:-1]:add(path.relative_to(root),proof["files"][path.as_posix()],"Generated hg19")
            add(files[-1].relative_to(root),proof["receipt"],"Archived export receipt")
    elif kind=="CleanHistory":
        # Only redundant executed copies, with independent retained recovery evidence.
        for row in state["notebooks"].values():
            for attempt in row["attempts"]:
                require(re.fullmatch(r"r\d{3}-[0-9a-f]{32}",attempt["id"]),"Attempt identity")
                f=d/attempt["id"]/"completed.json"
                require(e.calculate_sha256(f)==attempt["completion_sha256"],"Unverified history")
                add((f.parent/"executed.ipynb").relative_to(root),e.read_json(f)["executed"],"Archived executed copy")
    else:
        for attempt,pin in state.get("retired",{}).items():
            data=e.read_json(d/("retire-"+attempt+".json"))
            require(ev.identity(data)==pin,"Changed retirement evidence")
            for name,h in data.items():
                require(Path(name).is_relative_to(BASE) and Path(name).name in (*FILES,"bing.npy"),"Foreign residue")
                add(name,h,"Obsolete authenticated checkpoint")
    plan=dict(run=run,kind=kind,items=items,bytes=sum(x["bytes"] for x in items.values()),
              protected=["raw","references","Git","source","unique evidence","active runs","unverified paths"])
    pin=ev.identity(plan)
    if confirm:
        require(confirm==pin,"Dry-run digest required")
        if kind!="CleanTemp":
            require(archive and archive.resolve(strict=True)==archive and not archive.is_relative_to(root)
                    and not root.is_relative_to(archive),"Independent archive required")
            for k,v in items.items():
                p=local(archive,k,regular=True)
                require(e.calculate_sha256(p)==v["sha256"] and not p.samefile(root/k),"Missing independent backup")
        for k,v in items.items():
            p=local(root,k,regular=True)
            require(not (parent/"active-fresh.json").exists() and e.calculate_sha256(p)==v["sha256"],"Changed cleanup")
            p.unlink()
    return dict(plan=plan,pin=pin,executed=bool(confirm))


_active=None
QC=("hm27_probe_missingness_checkpoint.npz","hm450_probe_missingness_checkpoint.npz")


def begin(r,n,a):
    global _active
    _active=(r,n,a)


def track_calibration(folder):
    if not _active:return
    r,n,a=_active
    if n=="701":
        note=dict(folder=folder.relative_to(r.root).as_posix(),preparation=ev.identity(a["prepared"]))
        append(r.directory/a["id"]/("calibration-"+ev.identity(note)+".json"),note)


def track_stage(path):
    if not _active:return
    r,n,a=_active
    if not path.parent.name.startswith(".phase") or path.relative_to(r.root).parts[:2] not in (
            ("data","interim"),("data","processed")):return
    marker=r.directory/a["id"]/("stage-"+ev.identity(str(path))+".json")
    append(marker,dict(path=path.relative_to(r.root).as_posix(),preparation=ev.identity(a["prepared"])))


def qc_home(r,a):
    return local(r.directory,Path("qc202")/ev.identity(a["prepared"]))


def probe_home(args):
    r,a=e.active_attempt(*args)
    require(args[2]=="202","Unexpected QC checkpoint producer")
    home=qc_home(r,a)
    key=dict(run=r.directory.name,policy=r.policy_pin,preparation=home.name)
    home.mkdir(parents=True,exist_ok=True)
    marker=home/"context.json"
    if not marker.exists():
        require(not any(home.iterdir()),"Unbound QC checkpoint")
        append(marker,key)
    require(e.read_json(marker)==key,"Foreign QC checkpoint")
    for name in QC:
        path=local(home,name)
        pin=home/(name+".json")
        intent=home/(name+".next")
        if intent.exists():
            item=e.read_json(intent)
            require(item["context"]==key and item["name"]==name,"Changed QC journal")
            if path.exists() and e.calculate_sha256(path)==item["sha256"]:intent.replace(pin)
            elif not path.exists() or (pin.exists() and e.calculate_sha256(path)==e.read_json(pin)["sha256"]):
                intent.unlink()
            else:raise ValueError("Ambiguous checkpoint commit")
        if pin.exists() or path.exists():
            proof=e.read_json(pin)
            require(proof["context"]==key and proof["name"]==name and
                    proof["sha256"]==e.calculate_sha256(local(home,name,regular=True)),"Changed QC checkpoint")
    return home


def commit_probe(temp,path,args):
    r,a=e.active_attempt(*args)
    home=qc_home(r,a)
    require(path.parent==home and path.name in QC and temp==path.with_suffix(".tmp.npz"),"Unexpected probe path")
    proof=dict(context=e.read_json(home/"context.json"),name=path.name,sha256=e.calculate_sha256(temp),at=e.now())
    intent=home/(path.name+".next")
    e.write_json(intent,proof)
    temp.replace(path)
    intent.replace(home/(path.name+".json"))
    e.write_json(r.directory/a["id"]/"checkpoint.json",proof)


def residues(r,n,a):
    result={}
    if n=="202":
        home=qc_home(r,a)
        if home.exists():
            key=dict(run=r.directory.name,policy=r.policy_pin,preparation=home.name)
            require(e.read_json(home/"context.json")==key,"Foreign QC state")
            for name in QC:
                path=local(home,name)
                if path.exists():
                    proof=e.read_json(home/(name+".json"))
                    require(proof["context"]==key and proof["name"]==name,"Checkpoint ownership")
                    result[path]=proof["sha256"]
                temp=path.with_suffix(".tmp.npz")
                if temp.is_file():result[temp]=e.calculate_sha256(temp)
    attempts=[a]+[x["attempt"] for x in r.state.get("interruptions",[]) if x["number"]==n
                  and x["scenario"]==r.state["scenario"]]
    for attempt in attempts:
        attempt_dir=local(r.directory,attempt["id"])
        if n=="700":
            for tmp in attempt_dir.glob("phase7-700-*"):
                for name in ("phase7_700_primary_bing_matrix.npy","benchmark-restart-validation.npz",
                             "benchmark-execution-envelope.json","benchmark-resource-envelope.json"):
                    scratch=local(attempt_dir,Path(tmp.name)/name)
                    if scratch.is_file():result[scratch]=e.calculate_sha256(scratch)
        if n=="701":
            for marker in attempt_dir.glob("calibration-*.json"):
                note=e.read_json(marker)
                rel=Path(note["folder"])
                require(len(rel.parts)==7 and rel.parts[:4]==BASE.parts and
                        rel.parts[5]=="calibration" and re.fullmatch(r"run-[\w-]+",rel.name) and
                        marker.name=="calibration-"+ev.identity(note)+".json" and
                        note["preparation"]==ev.identity(attempt["prepared"]),"Foreign calibration")
                for name in ("bing.npy","bing.partial.npy"):
                    scratch=local(r.root,rel/name)
                    if scratch.is_file() and scratch not in result:
                        result[scratch]=e.calculate_sha256(scratch)
        for marker in attempt_dir.glob("stage-*.json"):
            note=e.read_json(marker)
            path=local(r.root,note["path"])
            require(note["preparation"]==ev.identity(attempt["prepared"]) and
                    marker.name=="stage-"+ev.identity(str(path))+".json" and
                    re.fullmatch(r"\.phase\d+-"+n+r"-candidate-[\w-]+",path.parent.name) and
                    path.parts[len(r.root.parts):len(r.root.parts)+2] in (("data","interim"),("data","processed")),
                    "Foreign staging residue")
            if path.exists():result[path]=e.calculate_sha256(path)
            if n=="203" and path.suffix==".npy":
                build=path.with_suffix(".building.npy")
                if build.is_file():result[build]=e.calculate_sha256(build)
    return result

