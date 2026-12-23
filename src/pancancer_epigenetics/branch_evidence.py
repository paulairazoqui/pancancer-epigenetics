"""Only the sealed matched statistic can be imported. Always classify in the target branch."""
from copy import deepcopy
from pathlib import Path
import os
from . import current_evidence as ev, run_policy, runtime_identity
from .utils.file_checks import read_guard


def signature(meta,r,m,rows):
    import numpy as np
    from hashlib import sha256
    def axis(frame,key):
        out={}
        for name in sorted({row[key] for row in rows}):
            x=np.ascontiguousarray(frame[name].to_numpy(dtype="<f8"))
            out[name]=sha256(x.tobytes()).hexdigest()
        return out
    return ev.identity([meta.reset_index().values.tolist(),rows,axis(r,"rna_component"),
                        axis(m,"methylation_component")])


def comparable(prepared, root):
    """Remove only two separately authenticated workspace-specific runtime references."""
    clone=deepcopy(prepared)
    runtime=clone["settings"]["runtime"]
    runtime.pop("approval")
    for who in ("kernel","controller"):
        context=runtime["stage"][who]
        path=str(root/"src")
        if (context["environment"]["PYTHONPATH"]!=path or context["import_path"].count(path)!=1
                or context["import_path"][0 if who=="kernel" else 1]!=path):
            raise ValueError("Incorrect source mapping")
        context["environment"]["PYTHONPATH"]="{workspace}/src"
        context["import_path"][context["import_path"].index(path)]="{workspace}/src"
    return ev.identity(clone)


def inventory(labels):
    return {b:sorted(k for k,v in labels.items() if v["status"] in keep)
            for b,keep in (("primary",("RETAINED","RETAINED_WITH_CAUTION")),("strict",("RETAINED",)))}


def export(primary):
    from . import method205
    from .execution_runner import read_json
    from .autonomous import checkpoint
    primary.validate_chain()
    if primary.plan['branch']!='primary' or any(
            row['state'] not in ('VALIDATED','NOT_APPLICABLE') for row in primary.state['notebooks'].values()):
        raise ValueError("Primary execution is incomplete")
    a,=primary.state["notebooks"]["205"]["attempts"]
    folder=primary.directory/a["id"]
    saved=read_json(folder/"completed.json")
    if (a["status"]!="VALIDATED" or a['policy']!=primary.policy_pin
            or runtime_identity.calculate_sha256(folder/"completed.json")!=a["completion_sha256"]
            or saved!=dict(checkpoint(primary,"205",a),approvals=saved["approvals"])):
        raise ValueError("Missing authenticated completion")
    graph=primary.graph(primary.registries()[0])
    if (primary.prepare_next("205")[1]!=a["accepted"]
            or primary.outputs("205",graph,a)!=a["result"]):
        raise ValueError("Changed primary inputs or results")
    primary.verify_packet(a,a["kernel"])
    receipt=method205.read(folder,dict(ev.context(primary,a),rules=method205.RULES,branch="primary"))
    return dict(tip=primary.tip,link=primary.link_pin,attempt=a["id"],policy=primary.policy_pin,
                preparation=comparable(a["prepared"],primary.root),native=ev.identity(receipt["native"]),
                matched=receipt["matched"],inventory=inventory(receipt["decision"]["dispositions"]))


def obtain(folder,binding,native):
    if binding.get("branch")!="strict" or not os.environ.get(run_policy.PIN):
        return None
    from .execution_runner import read_json
    directory=folder.parent
    policy=run_policy.read_policy(directory,os.environ[run_policy.PIN])
    if "primary_authority" not in policy:
        return None
    parent=policy["primary_authority"]
    with read_guard(directory.with_suffix(".matched.json")) as stream:
        import json
        packet=json.load(stream)
    a,=read_json(directory/"state.json")["notebooks"]["205"]["attempts"]
    if (ev.identity(packet)!=parent["packet"] or packet["policy"]!=parent["pin"]
            or a["id"]!=folder.name or a["policy"]!=binding["policy"]
            or ev.identity(a["prepared"])!=binding["preparation"]
            or packet["preparation"]!=comparable(a["prepared"],Path(policy["scope"]["workspace"]))):
        raise ValueError("Changed matched dependencies")
    return packet if packet["native"]==ev.identity(native) else None

