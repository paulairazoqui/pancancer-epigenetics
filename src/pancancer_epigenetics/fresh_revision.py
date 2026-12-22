"""Owner-pinned, hash-linked technical amendments and recoverable selective replay."""
import os,re,ast
from pathlib import Path
from . import execution_runner as e, continuation as ep, runtime_identity as rt,run_policy as rp
from .fresh_resources import require,AREA
from .current_evidence import identity

KEY="PANCANCER_FRESH_REVISION"


def invalidated(order,graph,changed):
    nodes=set(changed)
    for n in order:
        if graph[n][2]&nodes:nodes.add(n)
    return [n for n in order if n in nodes]


def modules(r,n):
    """Conservatively follow package-relative imports as well as the native static closure."""
    doc=e.read_notebook(r.root/r.paths[n])
    seen=set()
    pending=list(r.code(n,doc)["modules"])
    while pending:
        k=pending.pop()
        if k in seen:continue
        seen.add(k)
        if not k.endswith(".py"):continue
        for node in ast.walk(ast.parse((r.root/k).read_text(encoding="utf8"))):
            if not isinstance(node,ast.ImportFrom):continue
            base=Path(k).parents[node.level-1] if node.level else Path("src")
            base=base/Path(*(node.module or "").split("."))
            for rel in [base,*(base/item.name for item in node.names)]:
                if rel.name and (r.root/rel.with_suffix(".py")).is_file():
                    pending.append(rel.with_suffix(".py").as_posix())
    return seen



from copy import deepcopy
from .fresh_resources import local
from . import current_evidence as ev


def snapshot(r):
    """Capture only technical source, never notebook outputs or provider bytes."""
    return {**{path:[c.source for c in e.read_notebook(r.root/path).cells if c.cell_type=="code"]
               for path in r.paths.values()},
            **{p.relative_to(r.root).as_posix():[p.read_bytes().decode("utf8")]
               for p in (r.root/"src/pancancer_epigenetics").rglob("*.py")}}


def canonical(text):
    """Admit source-only fixes and narrow library compatibility edits. No new computations."""
    tree=ast.parse(text)
    for node in ast.walk(tree):
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute):
            if node.func.attr=="to_csv":
                for kw in node.keywords:
                    if kw.arg=="line_terminator":kw.arg="lineterminator"
            if node.func.attr=="iteritems" and not node.args and not node.keywords:
                node.func.attr="items"
    return ast.dump(tree)


def technical(before,after):
    require(before.keys()==after.keys(),"Unassigned implementation path")
    delta={}
    for k,v in after.items():
        if before[k]==v:continue
        require([canonical(s) for s in before[k]]==[canonical(s) for s in v],
                "Scientific or ambiguous change requires a new review: "+k)
        delta[k]=v
    return delta


def folder(root,plan):
    return local(root,AREA/("draft-"+plan["fresh_execution"]["run"]))


def chain(root,plan,pin):
    home=folder(root,plan)
    history=[]
    while pin:
        require(re.fullmatch("[a-f0-9]{64}",pin) and not (home/(pin+".revoked")).exists(),"Revoked correction")
        record=e.read_json(local(home,pin+".json",regular=True))
        if record["previous"]:
            marker=root/AREA/plan["fresh_execution"]["run"]/("amend-"+record["previous"]+".json")
            if marker.exists():require(e.read_json(marker)==dict(pin=pin),"Divergent amendment")
        require(identity(record)==pin and record["run"]==plan["fresh_execution"]["run"]
                and record["policy"]==e.calculate_sha256(root/AREA/(record["run"]+".policy.json")),
                "Changed correction authority")
        history.append(record)
        pin=record["previous"]
    for prior in history[1:]:
        link=root/AREA/plan["fresh_execution"]["run"]/("amend-"+(prior["previous"] or "initial")+".json")
        require(e.read_json(link)==dict(pin=identity(prior)),"Missing approval history")
    return history[::-1]


def load(root,plan):
    pin=os.environ.get(KEY)
    if not pin:return None
    return chain(root,plan,pin)[-1]


def impact(r,graph,changed):
    nodes=set(changed)
    while True:
        more=set(invalidated(r.order,graph,nodes))
        for n,routes in r.plan.get("outcome_routes",{}).items():
            if any(anchor in more or ("401" if anchor=="402" else "110") in more for anchor,_ in routes):
                more.add(n)
        if more==nodes:return [n for n in r.order if n in nodes]
        nodes=more


def outputs(row):
    result=row.get("result",{})
    for v in result.get("registered",{}).values():yield v["path"],v["sha256"]
    for p,v in result.get("files",{}).items():yield p,v["sha256"]


def eligible(path):
    name=Path(path)
    return (name.parts[:2] in (("data","interim"),("data","processed"),("config","manifests"))
            or name.parts[0]=="results") and not name.is_relative_to(AREA)


def transition(r,state,affected,registry):
    """Prepare a reversible same-volume handoff with explicit per-file identities."""
    from .fresh_resources import declarations
    old=deepcopy(state)
    active=state["notebooks"]
    strict=state["scenario"]=="strict"
    current=deepcopy(registry)
    moves=[]
    hold=deepcopy(state.get("deferred",{}))
    def move(src,dst,h):
        # Collapse restoration followed by invalidation. No transient stale publication.
        for entry in moves:
            if entry[1]==src:
                require(entry[2]==h,"Archive identity mismatch")
                entry[1]=dst
                return
        moves.append([src,dst,h])
    def park(row):
        for path,h in outputs(row):
            require(eligible(path),"Protected output cannot be moved "+path)
            move(path,"@/held/"+path,h)
    if strict:
        journal=e.read_json(r.directory/"scenario-switch.json")
        require(identity(journal)==state["switch"] and journal["ids"]==state["affected"],"Changed primary archive")
        current=deepcopy(journal["registry"])
        for n in state["affected"]:
            row=active[n]
            park(row)
            if n not in affected and row["state"] in ("VALIDATED","NOT_APPLICABLE"):
                hold[n]=dict(row=row,approvals={k:v for k,v in state["approvals"].items() if k.startswith(n+":")})
        proof=active["205"]["attempts"][0]["kernel"]["native_evidence"]["sensitivity"]
        for k,v in proof["files"].items():
            path=current["artifacts"][k]["path"]
            move(path,"@/held/"+path,v["sha256"])
        for path,h in journal["files"].items():
            require(eligible(path),"Protected archive path")
            move((r.directory/"primary"/path).relative_to(r.root).as_posix(),path,h)
        move((r.directory/"scenario-switch.json").relative_to(r.root).as_posix(),"@/switch.json",
             e.calculate_sha256(r.directory/"scenario-switch.json"))
        old["notebooks"]=old.pop("primary")
        old["approvals"]=old.pop("primary_approvals")
        for key in ("affected","switch"):old.pop(key)
    for scenario in ("primary","strict"):
        report=r.directory/(scenario+"-report.json")
        if report.exists():move(report.relative_to(r.root).as_posix(),"@/"+report.name,e.calculate_sha256(report))
    declarations_by_key=declarations(r.root)["artifacts"]
    for n in affected:
        hold.pop(n,None)
        row=old["notebooks"][n]
        for path,h in outputs(row):
            require(eligible(path) or n in ("101","111"),"Protected output")
            if n not in ("101","111") or path.startswith(("data/interim/","data/processed/")):
                move(path,"@/obsolete/"+path,h)
        for k in row.get("result",{}).get("registered",{}):
            require(current["artifacts"][k]==row["result"]["registered"][k],"Registry conflict")
            current["artifacts"][k]=declarations_by_key[k]
        old["notebooks"][n]=dict(path=r.paths[n],state="PENDING",attempts=[])
    old["approvals"]={k:v for k,v in old["approvals"].items() if k.split(":")[0] not in affected}
    old.update(scenario="primary",deferred=hold,preserved={n:identity(v) for n,v in old["notebooks"].items()
               if v["state"] in ("VALIDATED","NOT_APPLICABLE")})
    old.pop("last_checkpoint",None)
    old.pop("equivalence",None)
    return dict(moves=moves,registry=current,state=old)


def relocate(root,base,moves):
    """A move may be interrupted on either side of a rename. Verify every remaining destination."""
    def path(name):
        return local(base,name[2:]) if name.startswith("@/") else local(root,name)
    for src,dst,h in moves:
        a,b=path(src),path(dst)
        if b.exists():
            if b.stat().st_nlink==1 and e.calculate_sha256(b)==h and (not a.exists() or any(t==src for _,t,_ in moves)):
                continue
            raise ValueError("Ambiguous correction destination "+dst)
        require(a.is_file() and a.stat().st_nlink==1 and e.calculate_sha256(a)==h,"Missing or changed correction source "+src)
        b.parent.mkdir(parents=True,exist_ok=True)
        a.rename(b)
        require(e.calculate_sha256(b)==h,"Correction move changed")


def revision(r,review,previous):
    state=e.read_json(r.record)
    require(not state["fresh_complete"] and state.get("correction","")==previous,"Wrong correction head")
    require(state["policy"]==identity(review["policy"]) and state["plan"]==identity(review["plan"]),"Wrong execution")
    require(state["scenario"]=="strict" or not (r.directory/"scenario-switch.json").exists(),
            "Finish the pending scenario switch first")
    image=e.read_json(folder(r.root,r.plan)/"source.json")
    require(identity(image)==r.plan["fresh_execution"]["source"],"Changed original implementation")
    history=chain(r.root,r.plan,previous)
    old=review["layout"]["inventory"]
    for entry in history:
        image.update(entry["delta"])
        old=entry["inventory"]
    delta=technical(image,snapshot(r))
    current=ep.inventory(r)
    diff=ep.changes(old,current)
    files=set(diff["implementation"])
    require(not diff["method"] and files=={k for k in delta if k.endswith(".py")}
            and all(re.fullmatch(r"src/pancancer_epigenetics/(?:phase[1-7]|notebook_\d+|locus|tumor|platform|matched|leukocyte)\w*\.py",k)
                    for k in files),"Changed contract, framework or environment")
    sources=rp.scope(r)["sources"]
    changed={n for n,p in r.paths.items() if p in delta}
    used=set()
    if files:
        for n in r.order:
            hit=modules(r,n)&files
            if hit:changed.add(n)
            used.update(hit)
        require(files==used,"Ambiguous module impact")
    require(changed,"No technical change")
    registry=e.read_json(r.artifacts)
    affected=impact(r,r.graph(registry["artifacts"]),changed)
    from .fresh_execution import validate_attempt
    from .phase2_reconstruction import Reconstruction
    r.policy_pin=state["policy"]
    r.state=state
    for section in ("notebooks","primary"):
        for n,row in state.get(section,{}).items():
            require(row["state"] not in ("RUNNING","STALE"),"Reconcile interrupted work before correction")
            if row["state"]=="VALIDATED":validate_attempt(r,n,row)
            if n in affected:
                require(not Reconstruction.journal_path(r.artifacts,r.paths[n]).exists(),"Pending transaction")
                if row["state"] in ("FAILED","INTERRUPTED") and row["attempts"]:
                    a=row["attempts"][-1]
                    require(not (r.directory/a["id"]/"completed.json").exists()
                            and not (r.directory/a["id"]/"closure.json").exists()
                            and r.registry_identity()==a["registry_before"],"Unresolved publication")
    change=transition(r,state,affected,registry)
    return dict(run=r.directory.name,previous=previous,policy=state["policy"],prior=state,registry=registry,
                scenario=state["scenario"],direct=sorted(changed),affected=affected,sources=sources,delta=delta,
                diff=diff,inventory=current,implementation=rt.digest(current["implementation"]),transition=change)


def commit(path,value):
    """Windows rename publishes complete bytes without replacing a prior approval."""
    from tempfile import NamedTemporaryFile
    with NamedTemporaryFile(dir=path.parent,prefix=".proposal-",delete=False) as f:
        f.write(ev.encode(value))
        f.flush()
        os.fsync(f.fileno())
        tmp=Path(f.name)
    require(not path.exists(),"Immutable journal already exists")
    tmp.rename(path)


def propose(root,run,pin,previous=""):
    from .fresh_execution import reviewed,FreshRunner
    home=reviewed(root,run)
    review=e.read_json(home/"review.json")
    require(pin==identity(review) and e.read_json(root/AREA/"active-fresh.json")==dict(run=run,review=pin),"Wrong review")
    r=FreshRunner(root,review["plan"],root/AREA,run)
    rp.read_policy(r.directory,identity(review["policy"]))
    value=revision(r,review,previous)
    path=home/(identity(value)+".json")
    if not path.exists():commit(path,value)
    require(e.read_json(path)==value,"Damaged proposal")
    print("Inactive correction",path,"Affected",value["affected"])


def authorize(r,review,pin):
    os.environ[KEY]=pin
    value=load(r.root,r.plan)
    state=e.read_json(r.record)
    require(state.get("correction","") in (pin,value["previous"]),"Stale correction")
    require(ep.inventory(r)==value["inventory"] and rp.scope(r)["sources"]==value["sources"],"Changed implementation")
    if state.get("correction")!=pin:
        require(state==value["prior"],"Changed state since review")
        intent=r.directory/("amend-"+(value["previous"] or "initial")+".json")
        if not intent.exists():require(revision(r,review,value["previous"])==value,"Correction scope changed")
        else:require(e.read_json(intent)==dict(pin=pin),"Conflicting correction")


def apply_revision(r,review,pin):
    rp.check(r)
    value=load(r.root,r.plan)
    intent=r.directory/("amend-"+(value["previous"] or "initial")+".json")
    if not intent.exists():commit(intent,dict(pin=pin))
    require(e.read_json(intent)==dict(pin=pin) and not (r.directory/("amend-"+pin+".json")).exists(),
            "Stale correction approval")
    if r.state.get("correction")==pin:return
    require(r.state==value["prior"],"Wrong predecessor")
    step=value["transition"]
    require(e.read_json(r.artifacts) in (value["registry"],step["registry"]),"Unknown registry")
    base=local(r.directory,"revision-"+pin)
    relocate(r.root,base,step["moves"])
    rp.check(r)
    e.write_json(r.artifacts,step["registry"])
    state=step["state"]
    for v in state["deferred"].values():v.setdefault("from_pin",pin)
    state["correction"]=pin
    state["notebooks"]={n:state["notebooks"][n] for n in r.order}
    r.state=state
    r.save()


def restore(r,registry,ids):
    saved=r.state.get("deferred",{})
    require(set(saved)<=set(ids),"Different selection dependencies")
    for n,item in saved.items():
        row=item["row"]
        base=local(r.directory,"revision-"+item["from_pin"])
        for path,h in outputs(row):
            require(eligible(path),"Protected strict output")
            relocate(r.root,base,[("@/held/"+path,path,h)])
        registry["artifacts"].update(row.get("result",{}).get("registered",{}))
    return saved


def runtime(root,plan,number,record,actual,stage):
    pin=os.environ.get(KEY)
    if pin:
        history=chain(root,plan,pin)
        require(actual==history[-1]["implementation"],"Unreviewed implementation")
        for value in reversed(history):
            if number in value["affected"]:
                stage=dict(stage,rng=dict(stage["rng"],implementation=value["implementation"],source=value["sources"][number]),
                           revision=identity(value))
                return value["implementation"],stage,True
    return record["implementation_sha256"],stage,bool(pin)

