"""Disposable controller integration. The predecessor ledger never gets a retry."""
from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import nbformat
import pytest

from test_autonomous import issue, local, project, write_notebook
from pancancer_epigenetics import execution_runner as e, run_policy as p, prefix_review as pr
from pancancer_epigenetics import continuation as ep, method205 as a, current_evidence as ev

SUPERVISE = e.supervised_execution
PREFIX = [*range(100,107),*range(200,205)]


def predecessor(project,monkeypatch):
    root,plan=project
    plan["sequence"]=PREFIX+[205,206,400,401,451]
    for name in ["requirements.txt","pyproject.toml","config/paths.yaml",
                 *(f"docs/contracts/{x}.md" for x in ep.runtime_identity.REQUIRED),
                 "docs/DATA_HARMONIZATION_PLAN.md","docs/MODELING_POLICY.md","docs/TERMINOLOGY_GUIDE.md"]:
        path=root/name
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_text("fixture")
    for i,n in enumerate(plan["sequence"][3:],3):
        plan["notebooks"][str(n)]={"depends":[plan["sequence"][i-1]]}
        code="pass" if n!=205 else ("approved_sex_sensitivity_summary, sex_decision_receipt = "
                                   "apply_sex_decision(None,None)")
        write_notebook(root/f"notebooks/phase1_synthetic/{n}_fixture.ipynb",code)
    old=issue(project)
    execute=e.supervised_execution
    def fail(path,root,env):
        if path.parent.name.startswith("r205-"):
            raise PermissionError("synthetic refusal")
        return execute(path,root,env)
    with monkeypatch.context() as m:
        m.setattr(e,"supervised_execution",fail)
        with pytest.raises(PermissionError):
            old.run()
    return old


def setup(old, branch, stop=False):
    import tempfile
    home=Path(tempfile.mkdtemp()).resolve()/branch
    # Snapshot only synthetic fixture inputs. Do not copy predecessor evidence.
    root=home/"workspace"
    for n in ["work","config","docs","notebooks"]:
        shutil.copytree(old.root/n,root/n)
    for n in ["requirements.txt","pyproject.toml"]:
        shutil.copyfile(old.root/n,root/n)
    plan=deepcopy(old.plan)
    plan.update(branch=branch,current_methods=a.RULES)
    plan["notebooks"]["205"]["kernel_evidence"]='{"decision": receipt["decision"]}'
    for n in [205,206,400,401,451]:
        output=f"work/step{n}.json"
        plan["notebooks"][str(n)]["outputs"]=[output]
        code=f"from ab_fixture import stage\nstage({str(root)!r},{n})"
        if stop and n==206:
            code="raise RuntimeError('synthetic failure')"
        cells=[nbformat.v4.new_code_cell(code)]
        if n==205:
            cells=[nbformat.v4.new_code_cell(
                "from ab_fixture import prepare\nfrom pancancer_epigenetics import method205 as a\n"
                "_method_arguments = None\nprepare(_method_arguments)\n# seal-205-v2"),
                nbformat.v4.new_code_cell(
                "import json\nfrom pathlib import Path\nreceipt=a.read(*a.active(_method_arguments))\n"
                f"Path({str(root/output)!r}).write_text(json.dumps(receipt))")]
        nbformat.write(nbformat.v4.new_notebook(cells=cells),root/old.paths[str(n)])
    e.write_json(root/"config/definitive_execution.json",plan)
    (home/"epoch").mkdir()
    r=ep.Epoch(root,plan,home/"epoch","fixture")
    policy={k:v for k,v in p.read_policy(old.directory,old.policy_pin).items()
            if k not in ("decision205","classification401")}
    policy.update(predecessor_directory=str(old.directory.resolve()), scope=p.scope(r),current_methods=a.RULES,predecessor=old.policy_pin)
    policy_file=r.directory.with_suffix(".policy.json")
    e.write_json(policy_file,policy)
    pin=e.calculate_sha256(policy_file)
    state=e.calculate_sha256(old.record)
    origin=pr.inspect(old,"205",state)
    proposal=dict(run="fixture",order=r.order,policy=pin,
                  scope=dict(raw=policy["scope"]["raw"],policy_parent=old.policy_pin))
    witness=home/"witness"
    before,after=ep.inventory(old),ep.inventory(r)
    link=dict(state=state,predecessor=old.policy_pin,successor=pin,root=str(r.root),directory=str(r.directory),
              witness=str(witness),old_inventory=ev.identity(before),new_inventory=ev.identity(after),
              diff=ep.changes(before,after),changes={})
    link.update({"from":ev.identity(origin),"to":ev.identity(proposal)})
    path=home/"link.json"
    ep.append(path,link)
    return (old,r,path,ev.identity(link),witness,pin)


def test_epoch_rejection(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    args=setup(old,"primary",stop=True)
    r=args[1]
    with ep.linked(*args,create=True):
        with pytest.raises(OSError):
            with ep.linked(*args):
                pytest.fail("concurrent writer")
        r.state["notebooks"]["100"]["attempts"][0]["id"]="other"
        with pytest.raises(ValueError):
            r.save()
    with ep.linked(*args):
        previous=r.record.read_bytes()
        r.state["recovery_events"]=[]
        r.save()
    r.record.write_bytes(previous)
    with pytest.raises(ValueError,match="rollback"):
        with ep.linked(*args):
            pass
    old.directory.with_suffix(".revoked").touch()
    with pytest.raises(PermissionError,match="Revoked"):
        p.read_policy(r.directory,r.policy_pin)
    args[2].with_suffix(".revoked").touch()
    with pytest.raises(PermissionError):
        with ep.linked(*args):
            pass


def test_changed_inputs(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    args=setup(old,"primary")
    r=args[1]
    (r.root/"work/first.txt").write_text("tamper")
    with pytest.raises(ValueError):
        with ep.linked(*args,create=True):
            pass
    assert not r.record.exists()


def test_linked_chain(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    original=old.record.read_bytes()
    def real(path,root,env):
        env["PYTHONPATH"]=os.pathsep.join(str(Path(d).resolve()) for d in ("src","tests"))
        return SUPERVISE(path,root,env)
    monkeypatch.setattr(e,"supervised_execution",real)
    for branch in ["primary","strict"]:
        args=setup(old,branch)
        r=args[1]
        with ep.linked(*args,create=True):
            assert r.state["notebooks"]["205"]["state"]=="PENDING"
            assert len(r.inherited)==12
        # Reopen through the actual ledger after controller exit.
        with ep.linked(*args):
            r.run()
        with ep.linked(*args):
            r.validate_chain()
            assert all(row["state"]=="VALIDATED" for row in r.state["notebooks"].values())
            assert r.state["notebooks"]["205"]["attempts"][0]["id"]!=old.state["notebooks"]["205"]["attempts"][0]["id"]
            assert e.read_json(r.root/"work/step451.json")["branch"]==branch
            assert e.read_json(r.root/"work/step451.json")["pairs"]==1
        assert old.record.read_bytes()==original



def test_failure_confirmed(project,local,monkeypatch):
    old=predecessor(project,monkeypatch)
    args=setup(old,"primary",stop=True)
    r=args[1]
    with ep.linked(*args,create=True):
        with pytest.raises(RuntimeError,match="synthetic failure"):
            r.run()
    with ep.linked(*args):
        assert r.state["notebooks"]["206"]["state"]=="FAILED"
        assert not r.state["notebooks"]["400"]["attempts"]
        with pytest.raises(ValueError,match="Blocked notebook"):
            r.run()
        assert len(r.state["notebooks"]["206"]["attempts"])==1
