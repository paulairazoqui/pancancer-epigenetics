"""Disposable clean-state engineering. No production directory or scientific workload."""
import json,os,shutil,subprocess,sys
from pathlib import Path
from datetime import datetime,timedelta,timezone
from types import SimpleNamespace
import numpy as np
import pytest
from pancancer_epigenetics import (fresh_execution as fx,fresh_resources as fr,fresh_lifecycle as life,
    fresh_scenarios as fs,fresh_revision as rev,phase7_connectivity as mc,method205 as method,
    execution_runner as e,run_policy as rp,current_evidence as ev,continuation as ep)
from test_autonomous import project,local,write_notebook


def test_declared_graph():
    root=Path.cwd()
    r=fx.structure(root,"synthetic")
    reg=fr.declarations(root)
    assert all(v["sha256"]=="0"*64 and v["shape"] is None for v in reg["artifacts"].values())
    g=r.graph(reg["artifacts"])
    assert len(fr.graph_check(r,reg))==52
    dirty=fs.affected(r.order,g,dict(primary=["a","b"],strict=["a"]))
    assert len(dirty)==22
    assert not set(map(str,[*range(300,312),107,108,109,111,112]))&set(dirty)
    assert {"206","400","401","451","701","800"}<=set(dirty)
    assert fs.affected(r.order,g,dict(primary=[],strict=[]))==[]
    assert fs.affected(r.order,g,dict(primary=["a"],strict=["a"]))==[]
    assert rev.invalidated(r.order,g,["800"])==["800"]
    assert "205" not in rev.invalidated(r.order,g,["206"])
    assert "451" in rev.invalidated(r.order,g,["206"])
    for n in ("111","202","205","206","700","701"):
        doc=e.read_notebook(r.root/r.paths[n])
        if n=="701":
            import tempfile
            with tempfile.TemporaryDirectory() as d:
                e.write_json(Path(d)/"state.json",dict(scenario="primary"))
                e.runner_operator.decorate(n,doc,(d,str(root),n,"fixture"))
                fs.decorate(n,doc,(d,str(root),n,"fixture"))
                assert doc.cells[13].source.count('prepare_bing_cache(calibration_directory / "bing.npy")')==2
        else:doc=r.notebook_for_attempt(n,doc,dict(id="r"+n+"-fixture"))
        for cell in doc.cells:
            if cell.cell_type=="code":compile(cell.source,n,"exec")


def test_offline_inputs(tmp_path):
    root=tmp_path
    manifest=root/"provider.tsv"
    manifest.write_text("id\tfilename\tsize\tmd5\nkey\tfile\t3\t900150983cd24fb0d6963f7d28e17f72\n")
    item=dict(references={},raw={},fixed={manifest.name:e.calculate_sha256(manifest)},
              payloads={manifest.name:dict(folder="data/raw/test")})
    path=root/"data/raw/test/key/file"
    with pytest.raises((FileNotFoundError,ValueError)):fr.inputs(root,item)
    assert not (root/"data/interim").exists()
    path.parent.mkdir(parents=True)
    path.write_bytes(b"abc")
    assert fr.inputs(root,item)["payloads"]["data/raw/test"]["count"]==1
    path.write_bytes(b"abd")
    with pytest.raises(ValueError,match="integrity"):fr.inputs(root,item)
    with pytest.raises(PermissionError):fr.block("socket.connect",(None,("10.1.2.3",443)))
    fr.block("socket.connect",(None,("127.0.0.1",8000)))
    with pytest.raises(OSError):fr.capacity(root,2**70)
    fr.prepare_directories(root,["data/interim","data/processed","results"])
    assert (root/"data/interim").is_dir() and (root/"data/processed").is_dir()


def test_annotations_new_and_resume(tmp_path,monkeypatch):
    root=tmp_path
    (root/"config").mkdir()
    for name in ("fresh_raw.json","fresh_inputs.json"):
        shutil.copyfile(Path("config")/name,root/"config"/name)
    e.write_json(root/"config/raw_data_registry.json",fr.raw_template(root))
    folder=root/fr.AREA/"fixture"
    folder.mkdir(parents=True)
    plan=dict(runtime_approval_sha256="test",fresh_execution=dict(run="fixture"))
    r=SimpleNamespace(directory=folder,plan=plan,root=root,state={},raw=root/"config/raw_data_registry.json",
                      fingerprint=lambda name:e.calculate_sha256(root/name))
    r.save=lambda:e.write_json(folder/"state.json",r.state)
    monkeypatch.setattr(rp,"check",lambda x:None)
    calls=[]
    stages={k:dict(r=dict(sha256="fixture")) for k in fr.ann.LAYOUT}
    stages.update({"205":dict(generate="205-hg19")})
    stages["451"]["generate"]="451"
    def export(root,key):
        calls.append(key)
        files=fr.ann.members(root,key)
        files[-1].parent.mkdir(parents=True)
        for p in files[:-1]:p.write_bytes(b"fixture-output")
        e.write_json(files[-1],dict(runtime=dict(stage=key,approval="test",sha256="fixture"),
                     outputs={p.as_posix():e.calculate_sha256(p) for p in files[:-1]},
                     resources=e.read_json(root/"config/fresh_inputs.json")["references"] if key=="451" else []))
        return subprocess.CompletedProcess([],0)
    monkeypatch.setattr(fr.rl,"invoke",export)
    for _ in range(2):fr.generate(r,dict(stages=stages))
    assert calls==["205-hg19","451"]
    assert len(fr.generated(root,plan,"451",dict(stages=stages)))==3
    fr.ann.members(root,"451")[0].write_bytes(b"tamper")
    with pytest.raises(ValueError):fr.generate(r,dict(stages=stages))


def test_stop_then_resume(project,local,monkeypatch):
    from test_autonomous import issue
    root,plan=project
    runner=issue(project)
    runner.__class__=fx.FreshRunner
    runner.state.update(scenario="primary")
    runner.save()
    monkeypatch.setattr(runner,"next_scenario",lambda:False)
    stop=runner.directory/"stop.request"
    stop.touch()
    with pytest.raises(InterruptedError):runner.run()
    assert not runner.state["notebooks"]["100"]["attempts"]
    stop.rename(stop.with_suffix(".ack"))
    runner.open()
    runner.run()
    assert all(row["state"]=="VALIDATED" for row in runner.state["notebooks"].values())


def test_same_execution_checkpoint_retirement(tmp_path,monkeypatch):
    directory=tmp_path/fr.AREA/"fixture"
    attempt=directory/"r701-test"
    attempt.mkdir(parents=True)
    home=tmp_path/life.BASE/("a"*64)
    cal=home/"calibration/run-test"
    cal.mkdir(parents=True)
    for name in ["report.json","envelope.json"]:(cal/name).write_text("{}")
    signature=dict(run="fixture",scenario="primary",policy="pin",preparation=ev.identity({}),state=home.name)
    ep.append(home/"fresh.json",signature)
    monkeypatch.setattr(life,"_session",(home,signature,attempt))
    payload=home/"primary.npz"
    mc.write_state(payload,"context",19,dict(x=np.arange(3)))
    assert mc.read_state(payload,"context",{"x"})[0]==19
    with pytest.raises(ValueError):mc.read_state(payload,"foreign",{"x"})
    cache=cal/"bing.npy"
    np.save(cache,np.zeros((2,3),dtype="float32"))
    e.write_json(cache.with_suffix(".json"),mc.cache_record(cache,"proof",(2,3),"float32"))
    e.write_json(attempt/"closure.json",{})
    e.write_json(attempt/"completed.json",dict(closure=e.calculate_sha256(attempt/"closure.json")))
    a=dict(id=attempt.name,prepared={},completion_sha256=e.calculate_sha256(attempt/"completed.json"),
           closure=attempt.name+"/closure.json",extra_paths=[(cal/"report.json").relative_to(tmp_path).as_posix()])
    row=dict(state="RUNNING",attempts=[a],result=dict(files={}))
    r=SimpleNamespace(directory=directory,root=tmp_path,state=dict(notebooks={"701":row},scenario="primary"),
                      order=[],policy_pin="pin",save=lambda:None,registries=lambda:({},{}))
    life.retire(r,"701")
    assert cache.exists() and payload.exists()
    row["state"]="VALIDATED"
    life.retire(r,"701")
    assert not cache.exists() and not payload.exists()
    assert (attempt/"closure.json").exists() and (cal/"report.json").exists()


def test_cleanup_guard(tmp_path,monkeypatch):
    root=tmp_path
    run="fixture"
    folder=root/fr.AREA/run
    folder.mkdir(parents=True)
    product=root/"data/processed/product"
    product.parent.mkdir()
    product.write_text("data")
    archive=tmp_path.parent/(tmp_path.name+"-backup")
    out=archive/"data/processed/product"
    out.parent.mkdir(parents=True)
    out.write_bytes(product.read_bytes())
    record=dict(path="data/processed/product",sha256=e.calculate_sha256(product))
    state=dict(run_id=run,fresh_complete=True,notebooks={"100":dict(state="VALIDATED",result=dict(registered={"p":record}))})
    e.write_json(folder/"state.json",state)
    monkeypatch.setattr(life.subprocess,"check_output",lambda *args,**kwargs:b"")
    dry=life.cleanup(root,run,"CleanDerived")
    assert product.exists() and dry["plan"]["bytes"]>0
    with pytest.raises(ValueError):life.cleanup(root,run,"CleanDerived","wrong",archive)
    with pytest.raises(ValueError):fr.local(root,"data/processed/../../config/paths.yaml")
    life.cleanup(root,run,"CleanDerived",dry["pin"],archive)
    assert not product.exists() and out.exists()
    (folder.parent/"active-fresh.json").touch()
    with pytest.raises(ValueError):life.cleanup(root,run,"CleanTemp")


from test_phase2_program_reconstruction import workspace,r_environment

@pytest.mark.parametrize("label",["RETAINED","RETAINED_WITH_CAUTION"])
@pytest.mark.local_r
def test_selection(workspace,r_environment,tmp_path,monkeypatch,label):
    from runtime_fixture import authorized_exchange
    from test_phase2_program_reconstruction import context,run_cells,release
    authorized_exchange(tmp_path,"205")
    folder=tmp_path/"fixture"
    folder.mkdir()
    binding=dict(run="fixture",attempt="fixture",stage="205",rules=method.RULES,branch="primary")
    monkeypatch.setattr(method,"active",lambda args:(folder,binding))
    monkeypatch.setattr(method.stats,"proposal",lambda *args:(label,"fixture"))
    ns=context()
    run_cells(205,ns,stop=99)
    method.anchor(folder,binding)
    run_cells(205,ns,first=99,stop=112)
    r=SimpleNamespace(directory=tmp_path,root=Path.cwd(),paths={"205":str(next(Path("notebooks").glob("*/205_*.ipynb")))},code=lambda *args:{"notebook":"fixture"})
    monkeypatch.setattr(e,"active_attempt",lambda *args:(r,dict(id="fixture",prepared=dict(code=dict(notebook="fixture")))))
    try:
        proof=fs.variant(ns,())
        assert proof["sets"]["primary"]
        assert bool(proof["files"])==(label!="RETAINED")
        fs.check_variant(folder,ns["sex_decision_receipt"],proof)
    finally:release(ns)


def test_clean_authority(tmp_path,monkeypatch):
    root=tmp_path
    for name in ("fresh_plan","fresh_raw","fresh_outputs"):
        p=Path("config")/(name+".json")
        (root/p).parent.mkdir(exist_ok=True)
        shutil.copyfile(p,root/p)
    plan=e.read_json(root/"config/fresh_plan.json")
    for n in plan["sequence"]:
        write=next(Path("notebooks").glob(f"*/{n}_*.ipynb"))
        (root/write).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(write,root/write)
    for path in plan["notebooks"]["401"].get("inputs",[]):
        (root/path).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(path,root/path)
    run="fixture"
    def check(r):
        fr.clean_start(r,fr.declarations(root))
        return {}
    monkeypatch.setattr(fx,"availability",check)
    monkeypatch.setattr(fx.ops,"observe",lambda *args:None)
    monkeypatch.setattr(fx.ops,"freeze",lambda *args:dict(implementation_sha256="fixture",method_sha256="fixture",
        stages={str(n):dict(controller=True,kernel=True,rng=True,r=True,annotations={})
                for n in [*plan["sequence"],"205-hg19"]}))
    assert not (root/"data").exists()
    fx.preflight(root,run,"fixture",(datetime.now(timezone.utc)+timedelta(hours=1)).isoformat())
    draft=fx.reviewed(root,run)
    review=e.read_json(draft/"review.json")
    assert not (root/fr.AREA/run).exists()
    fx.install(root,draft,review,dict(run=run,review=ev.identity(review)))
    r=fx.FreshRunner(root,review["plan"],root/fr.AREA,run)
    r.open(start=True,policy_pin=ev.identity(review["policy"]))
    assert len(r.order)==52 and r.order[0]=="100"
    assert all(row["state"]=="PENDING" for row in r.state["notebooks"].values())
    rp.check(r,"100")
    r.directory.with_suffix(".revoked").touch()
    with pytest.raises(PermissionError):rp.check(r,"100")


def test_interrupted_switch(tmp_path,monkeypatch):
    d=tmp_path/fr.AREA/"fixture"
    folder=d/"a"/"selection"
    folder.mkdir(parents=True)
    new=folder/"catalog.csv"
    new.write_bytes(b"strict")
    product=tmp_path/"data/processed/catalog.csv"
    product.parent.mkdir(parents=True)
    product.write_bytes(b"primary")
    reg=dict(catalog=dict(path="data/processed/catalog.csv",sha256=e.calculate_sha256(product),
                          producer=dict(path="205")))
    proof=dict(sets=dict(primary=["x"],strict=[]),files=dict(catalog=dict(name="catalog.csv",
               size_bytes=6,sha256=e.calculate_sha256(new),shape=[0,1])))
    a=dict(id="a",kernel=dict(native_evidence=dict(sensitivity=proof)),result=dict(registered=reg))
    row=dict(attempts=[a],state="VALIDATED",result=a["result"])
    state=dict(approvals={},notebooks={"205":row,"206":dict(state="VALIDATED")})
    r=SimpleNamespace(root=tmp_path,directory=d,state=state,artifacts=tmp_path/"registry",
        verify_packet=lambda *args:None,registries=lambda:(reg,{}),order=["205","206"],
        paths={"205":"205","206":"206"},save=lambda:None,
        graph=lambda x:{"205":(None,None,set()),"206":(None,None,{"205"})})
    e.write_json(r.artifacts,dict(artifacts=reg))
    monkeypatch.setattr(rp,"check",lambda r:None)
    write=e.atomic_write
    def fail(*args):raise InterruptedError
    monkeypatch.setattr(e,"atomic_write",fail)
    with pytest.raises(InterruptedError):fs.switch(r)
    assert not product.exists()
    j=d/"scenario-switch.json"
    before=e.read_json(j)
    monkeypatch.setattr(e,"atomic_write",write)
    e.write_json(j,dict(before,files={}))
    with pytest.raises(ValueError):fs.switch(r)
    e.write_json(j,before)
    assert fs.switch(r)
    assert state["notebooks"]["206"]["state"]=="PENDING"
    assert product.read_bytes()==b"strict" and (d/"primary/data/processed/catalog.csv").read_bytes()==b"primary"

