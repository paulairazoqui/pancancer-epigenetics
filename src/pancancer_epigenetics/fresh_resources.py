"""Offline inputs and generated annotations for a single fresh execution."""
import csv, hashlib, io, json, os, shutil, stat, sys, tempfile
from pathlib import Path
from . import annotation_publication as ann, execution_runner as e, r_launcher as rl
from .utils.file_checks import read_guard, lease
from .current_evidence import identity
from .continuation import append

AREA=Path("data/interim/definitive_runs")
RESERVE=150*2**30
ORDER=[*range(100,107),*range(200,207),*range(300,312),400,401,*range(107,114),
       402,403,404,450,451,500,501,502,600,601,602,603,700,701,702,703,800]


def require(test,message):
    if not test: raise ValueError(message)


def local(root,name,*,regular=False):
    name=Path(name)
    require(name.parts and not name.anchor and '..' not in name.parts and ':' not in str(name),"Unsafe relative path")
    path=root/name
    require(path.resolve()==path and root.resolve()==root,"Redirected path")
    for part in (path,*path.parents):
        if part==root:break
        if os.path.lexists(part):
            flags=getattr(part.lstat(),"st_file_attributes",0)
            require(not part.is_symlink() and not getattr(part.lstat(),"st_reparse_tag",0) in
                    (0xA0000003,0xA000000C),"Reparse redirect")
            require(not flags & (0x1000|0x40000|0x400000),"Cloud-only file or directory "+str(part))
    if regular:require(path.is_file() and path.stat().st_nlink==1,"Missing or linked file "+str(path))
    return path


def block(event,args):
    if event in ("socket.connect","socket.sendto","socket.getaddrinfo","socket.gethostbyname"):
        address=args[1] if event in ("socket.connect","socket.sendto") else args[0]
        host=address[0] if isinstance(address,tuple) else address
        if host not in ("localhost","127.0.0.1","::1",None,""):
            raise PermissionError("Remote networking disabled during offline execution")


def offline():
    if not getattr(sys,"_pancancer_offline",False):
        sys.addaudithook(block)
        sys._pancancer_offline=True


def raw_template(root,receipt=None):
    data=e.read_json(root/"config/fresh_raw.json")
    resource=data["tcga"]["external_resources"]["sesame_hm450_hg38_annotation"]
    for name,entry in resource["files"].items():
        require("sha256" not in entry and "size_bytes" not in entry,"Historical SeSAMe input")
        if receipt:
            path=local(root,resource["canonical_dir"]+"/"+name,regular=True)
            entry.update(size_bytes=path.stat().st_size,sha256=receipt["files"][path.as_posix()])
        else:entry.update(size_bytes=0,sha256="0"*64)
    return e.validate_raw_data_registry(data)


def raw_scope(r):
    if not r.plan.get("fresh_execution"):return r.fingerprint("config/raw_data_registry.json")
    if hasattr(r,"state") and r.state.get("raw_ready"):
        marker=r.directory/"generated-451.json"
        require(e.calculate_sha256(marker)==r.state["generated"]["451"],"Changed generation authority")
        require(e.read_json(r.raw)==raw_template(r.root,e.read_json(marker)),"Modified effective raw registry")
    return r.fingerprint("config/fresh_raw.json")


def declarations(root):
    spec=e.read_json(root/"config/fresh_outputs.json")
    for item in spec["artifacts"].values():
        require(not {"shape","sha256","size_bytes"} & item.keys(),"Historical identity in declaration")
        # An unmaterialized declaration cannot be consumed. No real SHA-256 is inferred.
        item.update(shape=None,size_bytes=0,sha256="0"*64)
    return e.validate_artifact_registry(spec,raw_template(root))


def inputs(root,inventory,stack=None):
    """Single streaming provider pass. MD5 identifies provider members, SHA-256 seals the execution."""
    pins={}
    if stack is not None:
        stack.provider={}
        stack.callback(stack.provider.clear)
    for name,value in inventory["references"].items():
        path=Path(value["path"])
        require(path.resolve(strict=True)==path and path.stat().st_size==value["bytes"]
                and e.calculate_sha256(path)==value["sha256"],"Missing or changed "+name)
    for name,h in (inventory["fixed"]|inventory["raw"]).items():
        path=local(root,name,regular=True)
        if stack:stack.enter_context(lease(path))
        require(e.calculate_sha256(path)==h,"Changed mandatory input "+name)
    for name,item in inventory["payloads"].items():
        path=local(root,name,regular=True)
        with read_guard(path) as handle:raw=handle.read()
        require(hashlib.sha256(raw).hexdigest()==inventory["fixed"][name],"Changed provider manifest")
        rows=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),delimiter="\t")
        members=[]
        for row in rows:
            require(all(v and v==Path(v).name for v in (row["id"],row["filename"])),"Invalid provider key")
            rel="/".join([item["folder"],row["id"],row["filename"]])
            p=local(root,rel,regular=True)
            if stack:stack.enter_context(lease(p))
            size=int(row["size"])
            require(p.stat().st_size==size,"Provider length mismatch "+rel)
            m=hashlib.md5(usedforsecurity=False)
            h=hashlib.sha256()
            with read_guard(p) as f:
                while buf:=f.read(2**20):
                    h.update(buf)
                    m.update(buf)
            require(m.hexdigest()==row["md5"].lower(),"Provider integrity failure "+rel)
            if stack is not None:
                stack.provider[p]=(p.stat(),m.hexdigest(),h.hexdigest())
            members.append([row["id"],row["filename"],row["md5"],size,h.hexdigest()])
        require(members and len(members)==len({v[0] for v in members}),"Empty or duplicate provider manifest")
        pins[item["folder"]]=dict(count=len(members),digest=identity(sorted(members)))
    return dict(specification=identity(inventory),payloads=pins)


def capacity(root,minimum=RESERVE):
    free=shutil.disk_usage(root).free
    if free<minimum:raise OSError(f"Insufficient space: {free} free, {minimum} required")
    return free


def prepare_directories(root,paths):
    for name in sorted(set(paths)):
        folder=local(root,name)
        folder.mkdir(exist_ok=True,parents=True)
        with tempfile.NamedTemporaryFile(dir=folder,prefix=".write-test-") as probe:
            probe.write(b"check")
            probe.flush()


def graph_check(r,registry):
    require(r.plan["sequence"]==ORDER,"Unapproved order")
    g=r.graph(registry["artifacts"])
    for n in r.order:
        doc=e.read_notebook(local(r.root,r.paths[n],regular=True))
        for c in doc.cells:
            if c.cell_type=="code":compile(e.runtime_identity.unconditional(c.source),r.paths[n],"exec")
        r.code(n,doc)
        for path in r.spec(n).get("inputs",()):
            if not path.startswith(("data/processed/","data/interim/")):
                local(r.root,path,regular=True)
    return {n:sorted(g[n][2]) for n in r.order}


def locations(r,registry):
    paths={entry["path"] for entry in registry["artifacts"].values()}
    for n in r.order:paths.update(r.spec(n).get("outputs",()))
    paths.update(p.relative_to(r.root).as_posix() for key in ann.LAYOUT for p in ann.members(r.root,key))
    return sorted(p for p in paths if "{" not in p)


def clean_start(r,registry):
    names=locations(r,registry)
    for path in ("data/interim/phase8/executions","data/processed/perturbational_hypotheses/.701-state"):
        p=local(r.root,path)
        if p.exists():require(not any(p.iterdir()),"Historical recovery namespace occupied: "+path)
    # Provider exports in config are inputs. Local registration regenerates their indexes.
    for path in names:
        if path.startswith(("data/interim/","data/processed/","data/raw/tcga/annotations/")):
            require(not os.path.lexists(local(r.root,path)),"Existing generated product requires owner handling: "+path)
    folders=[str(Path(p).parent) for p in names]
    prepare_directories(r.root,folders+["data/interim","data/processed","results",str(AREA),"config"])


def receipt(root,plan,key,runtime):
    files=ann.members(root,key)
    for path in files:ann.require_clear(path)
    item=e.read_json(files[-1])
    expected=dict(stage=key,approval=plan["runtime_approval_sha256"],sha256=runtime["stages"][key]["r"]["sha256"])
    require(item["runtime"]==expected,"Incorrect annotation generator")
    hashes={p.as_posix():e.calculate_sha256(p) for p in files[:-1]}
    require(item["outputs"]==hashes,"Generated annotation changed")
    if key=="451":
        require(item["resources"]==e.read_json(root/"config/fresh_inputs.json")["references"],"Changed annotation resources")
    return dict(run=plan["fresh_execution"]["run"],files=hashes,receipt=e.calculate_sha256(files[-1]))


def generate(r,manifest):
    from .run_policy import check
    for key in ann.LAYOUT:
        check(r)
        marker=r.directory/("generated-"+key+".json")
        if not marker.exists():
            require(not any(p.exists() for p in ann.members(r.root,key)),"Uncommitted annotation")
            result=rl.invoke(r.root,key)
            result.check_returncode()
            check(r)
            append(marker,receipt(r.root,r.plan,key,manifest))
        require(e.read_json(marker)==receipt(r.root,r.plan,key,manifest),"Unverified annotation")
        recorded=r.state.setdefault("generated",{})
        pin=e.calculate_sha256(marker)
        require(recorded.setdefault(key,pin)==pin,"Annotation record changed")
        r.save()
    if not r.state.get("raw_ready"):
        target=raw_template(r.root,e.read_json(r.directory/"generated-451.json"))
        require(e.read_json(r.raw) in (raw_template(r.root),target),"Conflicting effective registry")
        e.write_json(r.raw,target)
        r.state["raw_ready"]=True
        r.save()
    raw_scope(r)


def generated(root,plan,n,runtime):
    key="205-hg19" if n=="205" else "451"
    require(runtime["stages"][n]["generate"]==key,"Unapproved annotation rule")
    run=root/AREA/plan["fresh_execution"]["run"]
    path=run/("generated-"+key+".json")
    require(e.read_json(run/"state.json")["generated"][key]==e.calculate_sha256(path),"Unknown annotation pin")
    proof=receipt(root,plan,key,runtime)
    require(e.read_json(path)==proof,"Foreign generated annotation")
    return {Path(p).relative_to(root).as_posix():dict(sha256=h,provider=key,release=proof["receipt"])
            for p,h in proof["files"].items()}


def telemetry(r,n):
    result=dict(scenario=r.state.get("scenario","primary"),free_bytes=shutil.disk_usage(r.root).free,
                checkpoint=r.state.get("last_checkpoint"),eta="unknown")
    if n and r.state["notebooks"][n].get("attempts"):
        path=r.directory/r.state["notebooks"][n]["attempts"][-1]["id"]/"checkpoint.json"
        if path.is_file():result["checkpoint"]=e.read_json(path)
    return result

