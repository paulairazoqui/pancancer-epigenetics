"""One discovery, two independently qualified families, one sequential controller."""
from copy import deepcopy
from pathlib import Path
import json, os
from . import current_evidence as ev, method205, execution_runner as e, run_policy as policy
from .branch_evidence import inventory
from .fresh_resources import local,require


def affected(order,graph,sets):
    require(set(sets["strict"])<=set(sets["primary"]),"Strict outside primary family")
    if sets["primary"]==sets["strict"]:return []
    dirty={"205"}
    for n in order:
        if dirty.intersection(graph[n][2]):dirty.add(n)
    return [n for n in order if n in dirty and n!="205"]


def decorate(n,doc,args):
    if n=="111":
        require("with requests.Session()" in doc.cells[11].source,"Unknown acquisition route")
        doc.cells[11].source=doc.cells[11].source.replace("        fetched = []",
            "        raise FileNotFoundError('Offline GDC association snapshot required')\n        fetched = []")
    if n=="202":
        cell=doc.cells[46]
        start=cell.source.index("PROBE_QC_CHECKPOINT_DIR = (")
        stop=cell.source.index("PROBE_QC_CHECKPOINT_INTERVAL",start)
        cell.source=cell.source[:start]+(
            "from pancancer_epigenetics.fresh_lifecycle import probe_home,commit_probe\n"
            f"PROBE_QC_CHECKPOINT_DIR = probe_home({args!r})\n")+cell.source[stop:]
        old="temporary_path.replace(checkpoint_path)"
        require(doc.cells[47].source.count(old)==1,"Changed 202 checkpoint protocol")
        doc.cells[47].source=doc.cells[47].source.replace(old,
            f"commit_probe(temporary_path,checkpoint_path,{args!r})")
    if n=="205":
        require("validate_discovery_tables(" in doc.cells[111].source,"Unknown NMF boundary")
        doc.cells[111].source+=("\nfrom pancancer_epigenetics.fresh_scenarios import variant\n"
                                 "_strict205 = variant(globals(), _method_arguments)\n")
    if n=="206":
        doc.cells[78].source=("from pancancer_epigenetics.fresh_scenarios import reuse_profile\n"
                              f"reuse_profile({args!r})\n")+doc.cells[78].source
    if n=="700":
        before='tempfile.TemporaryDirectory(prefix="phase7-700-")'
        require(before in doc.cells[15].source,"Unknown 700 scratch")
        doc.cells[15].source=doc.cells[15].source.replace(before,
             f'tempfile.TemporaryDirectory(prefix="phase7-700-", dir={str(Path(args[0])/args[3])!r})')
    if n=="701":
        # Calibration measures the complete cache in its original directory. Observed reads that cache.
        from .current_evidence import identity
        state=e.read_json(Path(args[0])/"state.json")
        namespace=identity([Path(args[0]).name,state.get("scenario","primary"),state.get("notebooks",{}).get(n,{}).get("attempts",[{}])[-1].get("prepared")])
        old=' / ".701-state" / EXECUTION_SPEC_HASH'
        require(old in doc.cells[11].source and 'primary_bing_matrix = prepare_bing_cache()' in doc.cells[13].source,
                "Changed checkpoint boundary")
        doc.cells[11].source=doc.cells[11].source.replace(old,
            ' / ".701-state" / execution.identity("local-state", ['+repr(namespace)+', EXECUTION_SPEC_HASH])')
        doc.cells[11].source+="\nfrom pancancer_epigenetics.fresh_lifecycle import mount\nmount(STATE_DIR,_runner_args)\n"
        doc.cells[13].source=doc.cells[13].source.replace("primary_bing_matrix = prepare_bing_cache()",
            'primary_bing_matrix = prepare_bing_cache(calibration_directory / "bing.npy")')


def variant(ns,args):
    """Evaluate the existing NMF and catalog cells from the authenticated source in an isolated namespace."""
    from .phase2_reconstruction import write_verified_csv,write_verified_json
    r,a=e.active_attempt(*args)
    folder=r.directory/a["id"]
    primary=ns["sex_decision_receipt"]
    sets=inventory(primary["decision"]["dispositions"])
    summary=dict(sets=sets,primary=ev.identity(primary),files={})
    if sets["strict"]==sets["primary"]:return summary
    source=e.read_notebook(r.root/r.paths["205"])
    require(r.code("205",source)["notebook"]==a["prepared"]["code"]["notebook"],"Changed discovery source")
    work=folder/"selection"
    work.mkdir()
    binding=dict(ns["_binding205"],branch="strict",derived_from=summary["primary"])
    first=ev.seal(work/"native",binding,primary["native"])
    ev.seal(work/"matched",dict(binding,native=first),primary["matched"])
    method205.anchor(work,binding)
    strict=method205.read(work,binding)
    scope=dict(ns,sex_decision_receipt=strict,_binding205=binding,_folder205=work)
    # The policy was applied once. Recompute all targeted factors and matching on the retained subset.
    for i in (99,*range(101,111),111):
        code=source.cells[i].source
        if i==99:code=code[code.index("primary_classes ="):]
        if i==111:code=code[:code.index("authenticate_m_values(")]
        exec(compile(e.runtime_identity.unconditional(code),f"strict 205 cell {i}","exec"),scope)
    catalog=scope["cross_omic_candidate_catalog"]
    write_verified_csv(work/"catalog.csv",catalog,float_format="%.17g")
    write_verified_json(work/"metadata.json",scope["program_discovery_metadata"])
    for name,path in (("candidate_pair_catalog","catalog.csv"),("program_discovery_metadata","metadata.json")):
        summary["files"]["phase2.205."+name]=dict(name=path,sha256=e.calculate_sha256(work/path),
             size_bytes=(work/path).stat().st_size,shape=list(catalog.shape) if name=="candidate_pair_catalog" else None)
    return summary


def check_variant(folder,primary,summary):
    sets=inventory(primary["decision"]["dispositions"])
    require(sets==summary["sets"] and summary["primary"]==ev.identity(primary),"Foreign sensitivity")
    keys=set() if sets["primary"]==sets["strict"] else {
        "phase2.205.candidate_pair_catalog","phase2.205.program_discovery_metadata"}
    require(set(summary["files"])==keys,"Incomplete sensitivity")
    if not keys:return
    work=folder/"selection"
    for name,item in summary["files"].items():
        expected="catalog.csv" if name.endswith("_catalog") else "metadata.json"
        require(item["name"]==expected and e.calculate_sha256(work/expected)==item["sha256"],"Changed strict products")
    binding=dict(primary["decision"]["binding"],branch="strict",derived_from=summary["primary"])
    strict=method205.read(work,binding)
    require(strict["native"]==primary["native"] and strict["matched"]==primary["matched"]
            and strict==e.read_json(work/"metadata.json")["sex_at_birth_sensitivity"]["decision"],
            "Changed common evidence")


def view(r):
    a,=r.state["notebooks"]["205"]["attempts"]
    result=deepcopy(a["result"])
    proof=a["kernel"]["native_evidence"]["sensitivity"]
    for k,v in proof["files"].items():
        result["registered"][k].update({field:v[field] for field in ("size_bytes","sha256","shape")})
    return result


def reuse_profile(args):
    from . import tumor_profile
    r,a=e.active_attempt(*args)
    if r.state.get("scenario")!="strict":return
    entry=r.state["primary"]["206"]["result"]["registered"]
    record,=[v for v in entry.values() if v["path"].endswith(".json") and 'metadata' in v["path"]]
    original=local(r.directory/"primary",record["path"],regular=True)
    require(e.calculate_sha256(original)==record["sha256"],"Changed primary diagnostics")
    tumor_profile._common=e.read_json(original)["profile"]["evidence"]


def switch(r):
    """Reentrant same-volume moves. The journal is committed before moving even one product."""
    row=r.state["notebooks"]["205"]
    a,=row["attempts"]
    proof=a["kernel"]["native_evidence"]["sensitivity"]
    dest=r.directory/"primary"
    dest.mkdir(exist_ok=True)
    pending=r.directory/"scenario-switch.json"
    if not pending.exists():
        policy.check(r)
        r.verify_packet(a,a["kernel"])
        artifacts,raw=r.registries()
        ids=affected(r.order,r.graph(artifacts),proof["sets"])
        if not ids:
            r.state["equivalence"]=dict(selection=proof,authority=r.policy_pin,
                    plan=e.digest(r.plan),primary=ev.identity(r.state["notebooks"]),shared=r.order)
            r.save()
            return False
        registry=e.read_json(r.artifacts)
        files={}
        for n in ids:
            result=r.state["notebooks"][n].get("result",{})
            for v in result.get("registered",{}).values():files[v["path"]]=v["sha256"]
            for path,v in result.get("files",{}).items():files[path]=v["sha256"]
        for k in proof["files"]:
            entry=artifacts[k]
            files[entry["path"]]=entry["sha256"]
        require(all(p.startswith(("data/interim/","data/processed/","results/")) and
                    not p.startswith("data/interim/definitive_runs/") for p in files),"Unsafe scenario output")
        from .fresh_revision import commit
        commit(pending,dict(state=ev.identity(r.state),files=files,ids=ids,registry=registry))
    journal=e.read_json(pending)
    require(journal["state"]==ev.identity(r.state),"Changed scenario boundary")
    policy.check(r)
    ids=affected(r.order,r.graph(journal["registry"]["artifacts"]),proof["sets"])
    require(ids and ids==journal["ids"],"Changed dependency cut")
    expected={}
    for n in ids:
        result=r.state["notebooks"][n].get("result",{})
        for v in result.get("registered",{}).values():expected[v["path"]]=v["sha256"]
        for p,v in result.get("files",{}).items():expected[p]=v["sha256"]
    for k in proof["files"]:
        v=a["result"]["registered"][k]
        require(v==journal["registry"]["artifacts"][k],"Changed selection source")
        expected[v["path"]]=v["sha256"]
    require(expected==journal["files"] and all(p.startswith(("data/interim/","data/processed/","results/"))
            and not p.startswith("data/interim/definitive_runs/") for p in expected),"Changed archive set")
    for path,digest in journal["files"].items():
        old=local(r.root,path)
        new=local(dest,path)
        if not new.exists():
            require(old.is_file() and old.stat().st_nlink==1 and e.calculate_sha256(old)==digest,"Lost primary output")
            new.parent.mkdir(parents=True,exist_ok=True)
            old.rename(new)
        require(e.calculate_sha256(new)==digest,"Archived product changed")
    registry=deepcopy(journal["registry"])
    for k,item in proof["files"].items():
        entry=registry["artifacts"][k]
        path=local(r.root,entry["path"])
        data=local(r.directory/a["id"]/"selection",item["name"],regular=True)
        if not path.exists():e.atomic_write(path,data.read_bytes().decode("utf-8"))
        require(e.calculate_sha256(path)==item["sha256"],"Failed variant install")
        entry.update(view(r)["registered"][k])
    ids=journal["ids"]
    for entry in registry["artifacts"].values():
        if entry["producer"]["path"] in {r.paths[n] for n in ids}:entry.update(sha256="0"*64,size_bytes=0,shape=None)
    from .fresh_revision import restore
    saved=restore(r,registry,ids)
    require(e.read_json(r.artifacts) in (journal["registry"],registry),"Unrecognized transition registry")
    e.write_json(r.artifacts,registry)
    r.state["primary"]=r.state["notebooks"]
    r.state["primary_approvals"]=r.state["approvals"]
    r.state["approvals"]={k:v for k,v in r.state["approvals"].items() if k.split(':')[0] not in ids}
    r.state["notebooks"]={n:(dict(state="PENDING",attempts=[],path=r.paths[n]) if n in ids else deepcopy(old))
                          for n,old in r.state["primary"].items()}
    for n,item in saved.items():
        r.state["notebooks"][n]=item["row"]
        r.state["approvals"].update(item["approvals"])
    r.state.pop("deferred",None)
    r.state["preserved"]={n:ev.identity(item["row"]) for n,item in saved.items()}
    r.state.update(scenario="strict",affected=ids,switch=ev.identity(journal))
    r.save()
    return True

