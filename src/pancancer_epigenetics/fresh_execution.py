"""Single-workspace, sequential current-run orchestration."""
from pathlib import Path
from contextlib import ExitStack
from datetime import datetime,timezone
import json,os,sys,shutil,subprocess,uuid
from . import execution_runner as e, current_evidence as ev, run_policy as rp, runtime_identity as rt
from . import fresh_resources as res, fresh_scenarios as scenarios, fresh_lifecycle as life
from . import local_operations as ops, continuation as ep
from .fresh_resources import require,local,AREA
from .utils.file_checks import read_guard,lease
from .utils.artifact_registry import _lock_artifact_registry

PLAN="config/definitive_execution.json"
APPROVAL="config/runtime_approval.json"
ART="config/artifact_registry.json"


def validate_attempt(r,n,row):
    a,=row["attempts"]
    require(a["status"]=="VALIDATED" and a["policy"]==r.policy_pin and a["result"]==row["result"],
            "Changed accepted identity")
    path=r.directory/a["id"]/"completed.json"
    completion=e.read_json(path)
    from .autonomous import checkpoint
    require(e.calculate_sha256(path)==a["completion_sha256"]
            and completion==dict(checkpoint(r,n,a),approvals=completion["approvals"]),
            "Invalid accepted completion")
    return a


class FreshRunner(e.Runner):
    fresh_controller=True
    inherited=()

    def authority(self):
        rp.check(self)

    def verify_inheritance(self):
        for n in self.inherited:
            require(self.state["primary"][n]==self.state["notebooks"][n],"Changed shared notebook "+n)

    def verify_shared(self):
        journal=e.read_json(self.directory/"scenario-switch.json")
        require(ev.identity(journal)==self.state["switch"] and journal["ids"]==self.state["affected"],
                "Changed sensitivity switch")
        self.inherited=tuple(n for n in self.order if n not in journal["ids"])
        self.verify_inheritance()
        primary=journal["registry"]["artifacts"]
        graph=self.graph(primary)
        artifacts,raw=self.registries()
        current=self.graph(artifacts)
        require(journal["ids"]==scenarios.affected(self.order,graph,
            self.state["notebooks"]["205"]["attempts"][0]["kernel"]["native_evidence"]["sensitivity"]["sets"]),
            "Changed scenario graph")
        for path,h in journal["files"].items():
            require(e.calculate_sha256(local(self.directory/"primary",path,regular=True))==h,
                    "Changed primary archive")
        for n in self.inherited:
            row=self.state["notebooks"][n]
            a=validate_attempt(self,n,row)
            _,prepared=self.prepare(n,graph,primary,raw)
            require(prepared==a["accepted"],"Incompatible shared computation "+n)
            expected=scenarios.view(self) if n=="205" else a["result"]
            require(self.outputs(n,current,a)==expected,"Shared output changed "+n)
            if n=="205":
                from . import method205
                folder=self.directory/a["id"]
                receipt=method205.read(folder,dict(ev.context(self,a),rules=method205.RULES,branch="primary"))
                native=a["kernel"]["native_evidence"]
                require(receipt["decision"]==native["decision"],"Foreign decision")
                scenarios.check_variant(folder,receipt,native["sensitivity"])

    def boundary(self,n):
        if self.state["notebooks"][n]["state"] in ("PENDING","RUNNING"):
            if (self.directory/"stop.request").exists():
                raise InterruptedError("Owner stop at a verified notebook boundary")
            res.capacity(self.root,2**30)

    def retire(self,n):
        life.retire(self,n)
        self.state["last_checkpoint"]=dict(notebook=n,at=e.now(),scenario=self.state["scenario"],
                                             state=self.state["notebooks"][n]["state"])
        self.save()

    def next_scenario(self):
        if self.state["scenario"]=="primary":
            self.monitor.stage("verify primary completion")
            require(not self.inspect_accepted(),"Primary results changed")
            for n,row in self.state["notebooks"].items():
                if row["state"]=="VALIDATED":validate_attempt(self,n,row)
            if scenarios.switch(self):
                self.monitor.stage("authenticate shared results")
                self.verify_shared()
                return True
        self.state["fresh_complete"]=True
        self.save()
        return False

    def write_execution_report(self):
        report=dict(run=self.directory.name,scenario=self.state["scenario"],authority=self.policy_pin,
            attempts={n:dict(state=row["state"],attempts=[a["id"] for a in row["attempts"]],
                    shared=n in self.inherited,result=ev.identity(row.get("result",row.get("nonexecution"))))
                         for n,row in self.state["notebooks"].items()})
        e.write_json(self.directory/(self.state["scenario"]+"-report.json"),report)


def reviewed(root,run):
    require(run and run not in (".","..") and e.re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,47}",run),"Invalid identifier")
    return local(root,AREA/("draft-"+run))


def structure(root,run):
    plan=e.read_json(root/"config/fresh_plan.json")
    plan["fresh_execution"]=dict(run=run)
    return FreshRunner(root,plan,root/AREA,run)


def availability(r,*,new=True,stack=None):
    root=r.root
    spec=e.read_json(root/"config/fresh_inputs.json")
    registry=res.declarations(root)
    graph=res.graph_check(r,registry)
    res.capacity(root,res.RESERVE if new else 2**30)
    if new:res.clean_start(r,registry)
    for key in res.rl.SCRIPTS:res.rl.resolve(key,root)
    checks=res.inputs(root,spec,stack)
    return dict(inputs=checks,graph=graph,outputs=ev.identity(registry),
                plan=e.calculate_sha256(root/"config/fresh_plan.json"),
                inventory=ep.inventory(r),annotations={"205-hg19":{}})


def preflight(root,run,owner,expires):
    """Create an inactive proposal only. A separately supplied digest is mandatory for Start."""
    require(owner.strip() and datetime.fromisoformat(expires)>datetime.now(timezone.utc),"Owner and future UTC expiry required")
    r=structure(root,run)
    draft=reviewed(root,run)
    require(not draft.exists() and not r.directory.exists(),"Choose a new execution identifier")
    layout=availability(r)
    draft.mkdir()
    from .fresh_revision import snapshot
    image=snapshot(r)
    ep.append(draft/"source.json",image)
    obs=draft/"observations"
    ops.observe(r,layout,obs)
    runtime=ops.freeze(r,layout,obs)
    for n,key in (("205","205-hg19"),("451","451")):
        runtime["stages"][n]["generate"]=key
    ep.append(draft/"runtime.json",runtime)
    r.plan.update(runtime_approval_sha256=e.calculate_sha256(draft/"runtime.json"),
           fresh_execution=dict(schema=1,run=run,offline=True,layout=ev.identity(layout),
            scenarios=["primary","strict"],source=ev.identity(image),manual_recovery=True,stop="notebook boundary"))
    policy=dict(schema=1,run=run,owner=owner,issued=e.now(),expires=expires,
                scope=rp.scope(r),current_methods=r.plan["current_methods"],fresh_execution=r.plan["fresh_execution"])
    ep.append(draft/"review.json",dict(layout=layout,plan=r.plan,policy=policy))
    print("Inactive proposal",draft/"review.json",flush=True)


def install(root,draft,review,active):
    """Exclusive reservation makes interrupted initialization resumable before kernel creation."""
    target=root/AREA/"active-fresh.json"
    run=review["policy"]["run"]
    directory=root/AREA/run
    if not target.exists():ep.append(target,active)
    require(e.read_json(target)==active and not directory.exists(),"Conflicting run")
    for name,body in (("config/raw_data_registry.json",res.raw_template(root)),(APPROVAL,e.read_json(draft/"runtime.json")),(PLAN,review["plan"]),(ART,res.declarations(root))):
        path=root/name
        if path.exists() and not (draft/path.name).exists():
            with read_guard(path) as src,(draft/path.name).open("xb") as dst:shutil.copyfileobj(src,dst)
        e.atomic_write(path,ev.encode(body).decode())
    require(e.calculate_sha256(root/APPROVAL)==review["plan"]["runtime_approval_sha256"],"Changed runtime draft")
    target=directory.with_suffix(".policy.json")
    if not target.exists():ep.append(target,review["policy"])
    require(e.calculate_sha256(target)==ev.identity(review["policy"]),"Foreign authority")


def execute(root,run,pin,create,ack=None,amendment=None):
    from .fresh_revision import KEY
    os.environ.pop(KEY,None)
    draft=reviewed(root,run)
    active=root/AREA/"active-fresh.json"
    require(pin and pin==e.calculate_sha256(draft/"review.json"),"Owner-approved review digest required")
    review=e.read_json(draft/"review.json")
    plan,policy=review["plan"],review["policy"]
    require(plan["fresh_execution"]["run"]==run and policy["scope"]["workspace"]==str(root)
            and plan["fresh_execution"]==policy["fresh_execution"]
            and datetime.fromisoformat(policy["issued"])<=datetime.now(timezone.utc)<datetime.fromisoformat(policy["expires"]),
            "Incorrect or expired authority")
    token=dict(run=run,review=pin)
    if create:require(not active.exists() and not (root/AREA/run).exists(),"Active or existing run")
    else:require(e.read_json(active)==token,"Not the active execution")
    r=FreshRunner(root,plan,root/AREA,run,progress=lambda msg:print(msg,flush=True))
    first=not r.directory.exists()
    require(not r.directory.with_suffix(".revoked").exists(),"Revoked")
    with ExitStack() as stack:
        if amendment:
            from .fresh_revision import authorize
            authorize(r,review,amendment)
        layout=availability(r,new=first,stack=stack)
        r.provider=stack.provider
        if amendment:layout["inventory"]=review["layout"]["inventory"]
        require(layout==review["layout"] and ev.identity(layout)==plan["fresh_execution"]["layout"],
                "Changed fresh execution prerequisites")
        if first:
            require(not amendment,"No amendment at initialization")
            require(e.calculate_sha256(draft/"runtime.json")==plan["runtime_approval_sha256"],"Wrong runtime")
            install(root,draft,review,token)
        r.open(start=first,policy_pin=ev.identity(policy))
        if amendment:
            require(not first,"No correction at Start")
        else:require("correction" not in r.state and not (r.directory/"amend-initial.json").exists(),
                     "Approved correction required")
        if first or "scenario" not in r.state:
            r.state.update(scenario="primary",fresh_complete=False)
            r.save()
        require(not r.state.get("fresh_complete"),"Execution already closed")
        for name in (PLAN,APPROVAL,"config/fresh_plan.json","config/fresh_inputs.json","config/fresh_outputs.json"):
            stack.enter_context(lease(root/name))
        for name in layout["inventory"]["implementation"]:
            stack.enter_context(lease(root/name))
        runtime=e.read_json(root/APPROVAL)
        rt.authenticate(runtime["stages"]["100"]["controller"],rt.observe())
        if amendment:
            from .fresh_revision import apply_revision
            apply_revision(r,review,amendment)
        res.generate(r,runtime)
        if r.state["scenario"]=="primary" and (r.directory/"scenario-switch.json").exists():
            scenarios.switch(r)
        if r.state["scenario"]=="strict":r.verify_shared()
        if not create:
            stop=r.directory/"stop.request"
            if stop.exists():stop.rename(stop.with_name("stop-"+uuid.uuid4().hex+".json"))
            if ack:
                matches=[n for n,row in r.state["notebooks"].items() if row["attempts"] and row["attempts"][-1]["id"]==ack]
                require(len(matches)==1,"Select the exact interrupted attempt")
                life.interrupt(r,matches[0],ack)
            for n in r.order:
                life.retire(r,n)
        r.run()
        require(r.state["fresh_complete"],"Incomplete execution")
        active.rename(r.directory/"closed.json")


def main():
    import argparse
    parser=argparse.ArgumentParser()
    for name in ("action","run","owner","expires","pin","attempt","kind","confirm","archive","amendment"):
        parser.add_argument("--"+name,default="")
    args=parser.parse_args()
    root=e.PROJECT_ROOT
    require(os.name=="nt" and root==Path.cwd(),"Use the approved Windows interpreter and project root")
    res.offline()
    review=reviewed(root,args.run)
    parent=root/AREA
    active=parent/"active-fresh.json"
    if args.action=="Stop":
        require(e.read_json(active)["run"]==args.run,"Wrong active run")
        ep.append(parent/args.run/"stop.request",dict(at=e.now()))
        return
    with ep.exclusive(root/"config/.fresh-controller.lock"), _lock_artifact_registry(parent/"runner"):
        if args.action=="Clean":
            print(json.dumps(life.cleanup(root,args.run,args.kind,args.confirm,Path(args.archive) if args.archive else None),indent=2))
        elif args.action=="Preflight":
            require(not active.exists(),"Active fresh run")
            preflight(root,args.run,args.owner,args.expires)
        elif args.action=="Correction":
            from .fresh_revision import propose
            propose(root,args.run,args.pin,args.amendment)
        elif args.action in ("Start","Resume"):
            execute(root,args.run,args.pin,args.action=="Start",args.attempt,args.amendment)
        else:raise ValueError("Unknown operation")

