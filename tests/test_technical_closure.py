"""Synthetic closure checks. No production run paths or runtime observations."""
import json,os,subprocess,shutil,sys
from pathlib import Path
from types import SimpleNamespace
from copy import deepcopy
from contextlib import ExitStack
from datetime import datetime,timezone,timedelta
import pandas as pd
import pytest

from scripts import local_workspace as ws
from pancancer_epigenetics import local_operations as op, prefix_review as pr, continuation as ep
from pancancer_epigenetics import execution_runner as e, current_evidence as ev, branch_evidence as be
from pancancer_epigenetics import run_policy as rp, method205 as method
from test_linked_ab import predecessor,setup,project,local


def stage(root=None):
    def context(role):
        ctx=dict(import_path=['','base'] if role=='controller' else ['base',''],
                 environment=dict(PYTHONPATH=None),python="exact")
        return pr.relocated(ctx,str(root/"src"),role=="kernel") if root else ctx
    h="new" if root else "old"
    s=dict(kernel=context("kernel"),controller=context("controller"),rng=dict(implementation=h,seed=42))
    return dict(settings=dict(runtime=dict(stage=s,implementation=h,approval=h)),inputs={"x":1})


def test_exact_runtime_delta(tmp_path):
    prior=stage()
    current=stage(tmp_path)
    delta={k:["old","new"] for k in ("implementation","approval")}
    src=str(tmp_path/"src")
    pr.compare(prior,current,delta,src)
    for key in ("seed","python","path","dependency","hash"):
        bad=deepcopy(current)
        s=bad["settings"]["runtime"]["stage"]
        if key=="seed":s["rng"]["seed"]=206
        if key=="python":s["controller"]["python"]="other"
        if key=="path":s["kernel"]["import_path"].append("other")
        if key=="dependency":bad["inputs"]["x"]=0
        if key=="hash":s["rng"]["implementation"]="other"
        with pytest.raises(ValueError):pr.compare(prior,bad,delta,src)


def test_strict_dependencies(tmp_path,monkeypatch):
    a,b=tmp_path/'primary',tmp_path/'strict'
    assert be.comparable(stage(a),a)==be.comparable(stage(b),b)
    folder=b/"run"/"attempt"
    folder.mkdir(parents=True)
    prepared=stage(b)
    attempt=dict(id="attempt",policy="pin",prepared=prepared)
    state=folder.parent/"state.json"
    e.write_json(state,dict(notebooks={"205":dict(attempts=[attempt])}))
    native={"inputs":"A"}
    packet=dict(policy="parent",native=ev.identity(native),matched={"rows":1},preparation=be.comparable(stage(a),a))
    evidence=b/"run.matched.json"
    e.write_json(evidence,packet)
    binding=dict(branch="strict",policy="pin",preparation=ev.identity(prepared))
    policy=dict(primary_authority=dict(packet=ev.identity(packet),pin="parent"),scope=dict(workspace=str(b)))
    monkeypatch.setenv(rp.PIN,"pin")
    monkeypatch.setattr(rp,"read_policy",lambda *args:policy)
    assert be.obtain(folder,binding,native)==packet
    assert be.obtain(folder,binding,{"inputs":"changed"}) is None
    prepared["inputs"]["x"]=2
    binding["preparation"]=ev.identity(prepared)
    e.write_json(state,dict(notebooks={"205":dict(attempts=[attempt])}))
    with pytest.raises(ValueError):be.obtain(folder,binding,native)
    evidence.write_text("{}")
    with pytest.raises(ValueError):be.obtain(folder,binding,native)


def test_inventories_and_score_change():
    labels={"r":{"status":"RETAINED"}}
    a=be.inventory(labels)
    assert a["primary"]==a["strict"]==["r"]
    labels["x"]={"status":"RETAINED_WITH_CAUTION"}
    assert be.inventory(labels)=={"primary":["r","x"],"strict":["r"]}
    m=pd.DataFrame({"project_id":["p"],"sex_at_birth":["M"]})
    score=pd.DataFrame({"x":[1.]})
    keys=[dict(rna_component="x",methylation_component="x")]
    first=be.signature(m,score,score,keys)
    assert first!=be.signature(m,score,-score,keys)


def test_local_ntfs(tmp_path):
    for name in ["OneDrive","OneDrive - Lab"]:
        for check in (ws.local,ep.isolated):
            with pytest.raises(ValueError):check(tmp_path/name/"x")
    source=tmp_path/"original"
    source.write_bytes(b"input")
    target=tmp_path/"archive"/"a"
    digest=ws.copy_one(source,target,ws.sha(source))
    other=tmp_path/"strict"/"a"
    ws.copy_one(source,other,digest)
    assert not other.samefile(target)
    assert not target.samefile(source)
    with ExitStack() as stack:
        ws.check_shared(tmp_path,{"a":digest},op.lease,stack)
        with pytest.raises(OSError):target.write_bytes(b"tamper")
    assert source.read_bytes()==b"input"
    with pytest.raises(ValueError):ws.member(tmp_path,"../escape")


def test_guarded_payloads(tmp_path):
    root=tmp_path
    name="data/raw/tcga/star_counts/key/file"
    path=root/name
    path.parent.mkdir(parents=True)
    path.write_bytes(b"abc")
    man=root/"manifest.txt"
    man.write_text("id\tfilename\tmd5\tsize\nkey\tfile\t900150983cd24fb0d6963f7d28e17f72\t3\n")
    obj=e.Runner.__new__(e.Runner)
    obj.root=root
    obj.leases=obj._verified=None
    obj.cache_misses=0
    args=("manifest.txt","data/raw/tcga/star_counts")
    original=obj.payload_identity(*args)
    with op.lease(path):

        branch=e.Runner.__new__(e.Runner)
        branch.root=root/"strict"
        branch.root.mkdir()
        shutil.copyfile(man,branch.root/man.name)
        branch.leases=branch._verified=None
        branch.cache_misses=0
        op.bind_inputs([obj,branch],dict(shared={name:ws.sha(path)}))
        assert obj.payload_identity(*args)==branch.payload_identity(*args)==original
        man.write_text(man.read_text().replace("9001","1001"))
        with pytest.raises(ValueError):obj.payload_identity(*args)


@pytest.mark.parametrize("outcome,code",[("complete",0),("failed",1),("interrupted",1)])
def test_read_only_monitor(tmp_path,outcome,code):
    target=tmp_path/"primary"/op.DIR/op.RUN/"status.json"
    target.parent.mkdir(parents=True)
    e.write_json(target,dict(state=outcome,run=op.RUN,notebook="205",last_kernel_observation=dict(index=3,total=4)))
    before=target.read_bytes()
    proc=subprocess.run(["pwsh","-NoProfile","-File","scripts/Operate.ps1","-Action","Monitor",
                        "-Workspace",str(tmp_path)],capture_output=True,text=True,timeout=25)
    assert proc.returncode==code,proc.stderr
    assert json.loads(proc.stdout)==json.loads(before) and before==target.read_bytes()


def test_missing_predecessor_and_expiration(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    args=setup(old,"primary")
    path=old.directory/old.state["notebooks"]["100"]["attempts"][0]["closure"]
    path.rename(path.with_suffix(".other"))
    with pytest.raises((OSError,ValueError)):
        with ep.linked(*args,create=True):pytest.fail("missing original")
    assert not args[1].record.exists()
    target=old.directory.with_suffix(".policy.json")
    x=e.read_json(target)
    x["expires"]=(datetime.now(timezone.utc)-timedelta(seconds=1)).isoformat()
    e.write_json(target,x)
    with pytest.raises(PermissionError,match="Expired"):rp.read_policy(old.directory,ws.sha(target))



def test_ps_setup_and_verification(tmp_path):
    package=tmp_path/"release"
    src=tmp_path/"source"
    home=tmp_path/"home"
    script=package/"candidate/scripts/Operate.ps1"
    script.parent.mkdir(parents=True)
    for name in ("Operate.ps1","local_workspace.py"):
        shutil.copyfile(Path("scripts")/name,script.parent/name)
    src.mkdir()
    (src/"input").write_bytes(b"payload")
    (src/"data").mkdir()
    (src/"data/immutable").write_bytes(b"source")
    (src/"manifest").write_text("id\tfilename\tmd5\tsize\nkey\tfile\t900150983cd24fb0d6963f7d28e17f72\t3\n")
    p=src/"data/raw/key/file"
    p.parent.mkdir(parents=True)
    p.write_bytes(b"abc")
    (package/"evidence").mkdir()
    e.write_json(package/"evidence/replay.json",{"files":{}})
    size={k:1 for k in ("shared_files","inherited_payloads","history","private_source",
                        "later_payloads","successor_runtime","prior_suffix")}
    data=dict(base={n:ws.sha(src/n) for n in ["manifest","input"]},history={},annotations={},prefix=["103"],
              common={"data/immutable":ws.sha(src/"data/immutable")},bytes=size,
              payloads=dict(manifest=dict(folder="data/raw",count=1,bytes=3,n="103")))
    e.write_json(package/"resources.json",data)
    for create in (False,True):
        ws.prepare(package,src,home,create)
        assert home.exists()==create
    assert (home/"archive/data/raw/key/file").read_bytes()==b"abc"
    assert not (home/"primary/data/raw/key/file").exists()
    assert not (home/"primary/data/immutable").samefile(home/"strict/data/immutable")
    with pytest.raises(ValueError):ws.prepare(package,src,home,True)


def test_interrupted_activation_and_rejection(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    args=setup(old,"primary")
    _,r,path,_,_,_=args
    review=dict(link=e.read_json(path),policy=e.read_json(r.directory.with_suffix(".policy.json")))
    r.directory.with_suffix(".policy.json").rename(r.directory.with_suffix(".old"))
    ep.append(r.directory.with_suffix(".transition.json"),review["link"])
    op.activate(r,review,None)
    assert rp.read_policy(r.directory,ev.identity(review["policy"]))==review["policy"]
    with pytest.raises(ValueError,match="Conflicting"):
        op.activate(r,dict(review,link={}),None)


def test_original_revocation(tmp_path):
    issued=datetime.now(timezone.utc)
    policy=dict(run="synthetic",schema=1,owner="fixture",issued=issued.isoformat(),
                expires=(issued+timedelta(minutes=30)).isoformat())
    original,archive,new=[tmp_path/n/"synthetic" for n in ("original","archive","new")]
    for p in (original,archive,new):p.mkdir(parents=True)
    for p in (original,archive):ep.append(p.with_suffix(".policy.json"),policy)
    target=dict(policy,predecessor_directory=str(archive),authority_source=str(original),
                predecessor=ev.identity(policy))
    ep.append(new.with_suffix(".policy.json"),target)
    assert rp.read_policy(new,ev.identity(target))==target
    original.with_suffix(".revoked").touch()
    with pytest.raises(PermissionError):rp.read_policy(new,ev.identity(target))


def test_isolated_supervised_import(tmp_path):
    import nbformat
    root=Path.cwd()
    target=tmp_path/"metadata.json"
    path=tmp_path/"metadata.ipynb"
    code=("import sys,json\nfrom pathlib import Path\n"
          "from pancancer_epigenetics import execution_runner as e\n"
          f"Path({str(target)!r}).write_text(json.dumps([sys.path[0],str(e.PROJECT_ROOT)]))")
    nbformat.write(nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(code)]),path)
    e.supervised_execution(path,root,dict(os.environ,PYTHONPATH=str(root/"src")))
    assert e.read_json(target)==[str(root/"src"),str(root)]

