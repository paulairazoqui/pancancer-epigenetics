"""No prior run, freeze package or production reference root."""
from types import SimpleNamespace
from pathlib import Path
from datetime import datetime,timedelta,timezone
from copy import deepcopy
import nbformat
import pytest
from test_autonomous import project,local
from pancancer_epigenetics import fresh_revision as rev, fresh_lifecycle as life, fresh_resources as fr
from pancancer_epigenetics import fresh_execution as fx, fresh_scenarios as fs
from pancancer_epigenetics import execution_runner as e, current_evidence as ev, run_policy as rp
from pancancer_epigenetics import continuation as ep,method205


def test_manual_attempts(tmp_path,monkeypatch):
    monkeypatch.setattr(rp,"check",lambda *args:None)
    state=dict(scenario="strict",notebooks={},approvals={})
    r=SimpleNamespace(paths={"205":"205"},directory=tmp_path,policy_pin="authority",state=state,save=lambda:None,spec=lambda n:{},
                      prepare_next=lambda n:(None,dict(k=1)),registry_identity=lambda:"original")
    for i in range(6):
        name="r205-"+str(i)
        d=tmp_path/name
        d.mkdir()
        a=dict(id=name,prepared={"k":1},policy=r.policy_pin,registry_before="original")
        state["notebooks"]["205"]=dict(state="INTERRUPTED",attempts=[a],path="205")
        if i==5:
            e.write_json(d/"kernel.json",dict(outcome="cell"))
            with pytest.raises(ValueError):life.interrupt(r,"205",name)
            break
        with pytest.raises(ValueError):life.interrupt(r,"205","wrong")
        life.interrupt(r,"205",name)
        assert state["notebooks"]["205"]["state"]=="PENDING"
    assert len(state["interruptions"])==5


def test_probe_recovery(tmp_path,monkeypatch):
    d=tmp_path/fr.AREA/"fixture"
    (d/"attempt").mkdir(parents=True)
    a=dict(id="attempt",prepared=dict(key=1),closure="attempt/closure.json")
    row=dict(state="INTERRUPTED",attempts=[a],result=dict(files={}))
    state=dict(notebooks={"202":row},scenario="primary")
    r=SimpleNamespace(directory=d,root=tmp_path,policy_pin="fixture",state=state,order=["202"],
                     spec=lambda n:{},registries=lambda:({},{}),save=lambda:None)
    monkeypatch.setattr(e,"active_attempt",lambda *args:(r,a))
    args=(str(d),str(tmp_path),"202","attempt")
    home=life.probe_home(args)
    x=home/life.QC[0]
    tmp=x.with_suffix(".tmp.npz")
    tmp.write_bytes(b"fixture")
    life.commit_probe(tmp,x,args)
    life.retire(r,"202")
    assert x.exists() and life.probe_home(args)==home
    x.write_bytes(b"changed")
    with pytest.raises(ValueError):life.probe_home(args)
    x.write_bytes(b"fixture")
    r.policy_pin="foreign"
    with pytest.raises(ValueError):life.probe_home(args)
    r.policy_pin="fixture"
    row["state"]="VALIDATED"
    e.write_json(d/a["closure"],{})
    receipt=d/"attempt/completed.json"
    e.write_json(receipt,dict(closure=e.calculate_sha256(d/a["closure"])))
    a["completion_sha256"]=e.calculate_sha256(receipt)
    save=r.save
    r.save=lambda:(_ for _ in ()).throw(InterruptedError())
    with pytest.raises(InterruptedError):life.retire(r,"202")
    state.pop("retired")
    r.save=save
    life.retire(r,"202")
    assert not x.exists() and (d/"attempt/checkpoint.json").exists()


def test_reject_old_state(tmp_path):
    (tmp_path/life.BASE).mkdir(parents=True)
    (tmp_path/life.BASE/"bing.npy").write_bytes(b"foreign")
    with pytest.raises(ValueError,match="Historical"):
        fr.clean_start(SimpleNamespace(root=tmp_path,order=[]),{"artifacts":{}})


@pytest.mark.parametrize("before,after",[("seed=42","seed=206"),("p=.05","p=.1"),("x=a+b","x=a-b"),
    ("cohort='TCGA'","cohort='other'"),("keep=['a']","keep=['b']")])
def test_methods_blocked(before,after):
    with pytest.raises(ValueError):rev.technical({"x":[before]},{"x":[after]})


def test_compatibility():
    assert rev.technical({"x":["a.to_csv(line_terminator=x)"]},{"x":["a.to_csv(lineterminator=x)"]})


def test_successive(project,local,monkeypatch):
    root,plan=project
    monkeypatch.setenv(rev.KEY, "")
    monkeypatch.delenv(rev.KEY)
    path=root/"config/artifact_registry.json"
    reg=e.read_json(path)
    (root/"data/processed").mkdir(parents=True)
    for v in reg["artifacts"].values():
        v["path"]=v["path"].replace("work/","data/processed/")
        nb=root/v["producer"]["path"]
        doc=e.read_notebook(nb)
        doc.cells[0].source=doc.cells[0].source.replace(repr(str(root/"work"))[:-1],repr(str(root/"data/processed"))[:-1]).replace("path.parent.parent","path.parent.parent.parent")
        nbformat.write(doc,nb)
    e.write_json(path,reg)
    e.write_json(root/"config/fresh_raw.json",{})
    monkeypatch.setattr(fr,"declarations",lambda root:deepcopy(reg))
    inv=dict(implementation={},method={})
    monkeypatch.setattr(ep,"inventory",lambda r:inv)
    run="fixture"
    r=fx.FreshRunner(root,plan,root/fr.AREA,run)
    folder=fx.reviewed(root,run)
    folder.mkdir(parents=True)
    image=rev.snapshot(r)
    ep.append(folder/"source.json",image)
    plan.update(branch="primary",current_methods=method205.RULES,fresh_execution=dict(run=run,source=ev.identity(image)))
    e.write_json(root/fx.PLAN,plan)
    t=datetime.now(timezone.utc)
    policy=dict(schema=1,owner="fixture",run=run,scope=rp.scope(r),issued=t.isoformat(),
                expires=(t+timedelta(hours=1)).isoformat(),current_methods=method205.RULES)
    ep.append(r.directory.with_suffix(".policy.json"),policy)
    review=dict(plan=plan,policy=policy,layout=dict(inventory=inv))
    ep.append(folder/"review.json",review)
    ep.append(root/fr.AREA/"active-fresh.json",dict(run=run,review=ev.identity(review)))
    r.open(start=True,policy_pin=ev.identity(policy))
    r.state.update(scenario="primary",fresh_complete=False)
    r.save()
    r.next_scenario=lambda:False
    r.run()
    previous=""
    untouched=deepcopy(r.state["notebooks"]["102"])
    for i,n in enumerate(["100","101","100"]):
        f=root/r.paths[n]
        doc=e.read_notebook(f)
        doc.cells[0].source+="\n# compatible change "+str(i)
        nbformat.write(doc,f)
        rev.propose(root,run,ev.identity(review),previous)
        pin,=[p.stem for p in folder.glob("?"*64+".json") if e.read_json(p)["previous"]==previous]
        rev.authorize(r,review,pin)
        if i==0:
            with monkeypatch.context() as m:
                write=e.write_json
                def crash(p,v):
                    if p==r.artifacts:raise InterruptedError
                    return write(p,v)
                m.setattr(e,"write_json",crash)
                with pytest.raises(InterruptedError):rev.apply_revision(r,review,pin)
            rev.authorize(r,review,pin)
        rev.apply_revision(r,review,pin)
        assert not (root/"data/processed/second.txt").exists()
        assert (root/"data/processed/first.txt").exists()==(n=="101")
        assert r.state["notebooks"]["101"]["state"]=="PENDING"
        assert r.state["notebooks"]["102"]==untouched
        if previous:
            with pytest.raises(ValueError):rev.authorize(r,review,previous)
            rev.authorize(r,review,pin)
        r.run()
        assert r.state["notebooks"]["102"]==untouched
        assert len(rev.chain(root,plan,pin))==i+1
        previous=pin
    (folder/(pin+".revoked")).touch()
    with pytest.raises(ValueError):rev.load(root,plan)


def test_strict_rewind_and_restore(tmp_path,monkeypatch):
    """A 401 change replays both 401s while the two 206 records stay distinct."""
    d=tmp_path/fr.AREA/"fixture"
    d.mkdir(parents=True)
    def published(path,tag):
        f=tmp_path/path
        f.parent.mkdir(parents=True,exist_ok=True)
        f.write_bytes(tag.encode())
        return e.calculate_sha256(f)
    def case(n):
        return "data/processed/"+n+".csv"
    primary={}
    current={}
    archived={}
    for n in ("205","206","401"):
        rel=case(n)
        primary_hash=published((d/"primary"/rel).relative_to(tmp_path),"primary"+n)
        strict_hash=published(rel,"strict"+n)
        archived[rel]=primary_hash
        for rows,h in ((primary,primary_hash),(current,strict_hash)):
            rows[n]=dict(state="VALIDATED",path=n,attempts=[dict(id=n)],
                         result=dict(registered={},files={rel:dict(sha256=h)}))
    local205=dict(path=case("205"),sha256=archived[case("205")],producer=dict(path="205"))
    strict=deepcopy(local205)
    strict["sha256"]=current["205"]["result"]["files"][case("205")]["sha256"]
    proof=dict(files={"catalog":strict},sets={"primary":["x"],"strict":[]})
    current["205"]=primary["205"]
    primary["205"]["attempts"][0].update(kernel=dict(native_evidence=dict(sensitivity=proof)))
    journal=dict(registry=dict(artifacts={"catalog":local205}),ids=["206","401"],files=archived)
    ep.append(d/"scenario-switch.json",journal)
    state=dict(scenario="strict",notebooks=current,primary=primary,approvals={"206:gate":"strict","401:gate":"old"},
               primary_approvals={"206:gate":"primary","401:gate":"former"},switch=ev.identity(journal),affected=journal["ids"])
    monkeypatch.setattr(fr,"declarations",lambda root:dict(artifacts={}))
    r=SimpleNamespace(directory=d,root=tmp_path,paths={n:n for n in primary})
    change=rev.transition(r,state,["401"],dict(artifacts={"catalog":strict}))
    # Pin the strict transition with the same policy reader and approval path used by Resume.
    r.plan={"fresh_execution":{"run":"fixture"}}
    r.order=list(primary)
    r.artifacts=tmp_path/"config/artifact_registry.json"
    r.artifacts.parent.mkdir()
    registry=dict(artifacts={"catalog":strict})
    e.write_json(r.artifacts,registry)
    e.write_json(d/"configuration.json",r.plan)
    e.write_json(tmp_path/fx.PLAN,r.plan)
    e.write_json(tmp_path/"config/fresh_raw.json",{})
    now=datetime.now(timezone.utc)
    r.fingerprint=lambda path:e.calculate_sha256(tmp_path/path)
    policy=dict(run="fixture",schema=1,owner="fixture",issued=now.isoformat(),
                expires=(now+timedelta(hours=1)).isoformat(),
                scope=dict(plan=e.digest(r.plan),raw=rp.raw_scope(r)))
    ep.append(d.with_suffix(".policy.json"),policy)
    r.policy_pin=ev.identity(policy)
    state.update(run_id="fixture",policy=r.policy_pin)
    change["state"].update(run_id="fixture",policy=r.policy_pin)
    r.state=state
    r.save=lambda:e.write_json(d/"state.json",r.state)
    r.save()
    homeDraft=fx.reviewed(tmp_path,"fixture")
    homeDraft.mkdir()
    value=dict(scenario="strict",affected=["401"],previous="",prior=state,run="fixture",
               policy=r.policy_pin,transition=change,registry=registry)
    pin=ev.identity(value)
    rev.commit(homeDraft/(pin+".json"),value)
    monkeypatch.setenv(rev.KEY,pin)
    home=d/("revision-"+pin)
    with monkeypatch.context() as m:
        move=rev.relocate
        def power_loss(root,base,moves):
            move(root,base,moves[:2])
            raise InterruptedError()
        m.setattr(rev,"relocate",power_loss)
        with pytest.raises(InterruptedError):rev.apply_revision(r,{},pin)
    rev.apply_revision(r,{},pin)
    rev.apply_revision(r,{},pin)
    assert r.state["correction"]==pin
    assert not (tmp_path/case("401")).exists() and (tmp_path/case("206")).read_bytes()==b"primary206"
    assert (home/"obsolete"/case("401")).read_bytes()==b"primary401"
    assert r.state["notebooks"]["401"]["state"]=="PENDING" and "401:gate" not in r.state["approvals"]
    assert set(r.state["deferred"])=={"206"}
    assert r.state["deferred"]["206"]["from_pin"]==pin
    (tmp_path/case("206")).rename(d/"primary"/case("206"))
    saved=rev.restore(r,change["registry"],["206","401"])
    assert saved["206"]["approvals"]=={"206:gate":"strict"}
    assert (tmp_path/case("206")).read_bytes()==b"strict206"
    assert (home/"held"/case("401")).read_bytes()==b"strict401"


def test_cross_scenario_impact():
    r=fx.structure(Path.cwd(),"fixture")
    graph=r.graph(fr.declarations(r.root)["artifacts"])
    affected=rev.impact(r,graph,["205"])
    assert "206" in affected and "800" in affected and "401" in affected
    assert not set(affected)&set(map(str,range(300,312)))
    assert rev.impact(r,graph,["800"])==["800"]


def test_stage_residue(tmp_path,monkeypatch):
    r=SimpleNamespace(root=tmp_path,directory=tmp_path/fr.AREA/"fixture",state={"scenario":"primary"})
    a=dict(id="r203-demo",prepared={"p":True})
    (r.directory/a["id"]).mkdir(parents=True)
    monkeypatch.setattr(life,"_active",(r,"203",a))
    target=tmp_path/"data/interim/methylation/.phase2-203-candidate-ab12/tmp.npy"
    target.parent.mkdir(parents=True)
    life.track_stage(target)
    target.write_bytes(b"test")
    unknown=target.with_suffix(".other")
    unknown.write_bytes(b"unknown")
    assert life.residues(r,"203",a)=={target:e.calculate_sha256(target)}

