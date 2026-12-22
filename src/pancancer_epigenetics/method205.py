"""Authenticated scientific rule execution. No human disposition input."""
from pathlib import Path
import json
import os

import numpy as np
import pandas as pd

from . import current_evidence as ev, matched205 as stats
from .phase2_programs import SAMPLE_COLUMNS, PAIR_COLUMNS, HM450

RULES = {"schema": 2, "method": "current-AB-1", "draws": 1000, "seed": 42,
         "rng": "PCG64-project-sex", "minimum_projects": 4, "technical_exclusion": False,
         "interaction": "Fisher-PM-mKH-all-BY-.05"}


def authorize(policy, plan):
    if (policy.get("current_methods") != RULES or plan.get("current_methods") != RULES
            or "decision205" in policy or "classification401" in policy
            or plan.get("branch") not in ("primary", "strict")):
        raise PermissionError("Incompatible or mixed method authority")


def active(args):
    from .execution_runner import active_attempt
    from .run_policy import check
    if not args or args[2] != "205":
        raise PermissionError("Missing current scientific authority")
    r, a = active_attempt(*args)
    authorize(check(r, "205"), r.plan)
    return r.directory/a["id"], dict(ev.context(r,a), rules=RULES, branch=r.plan["branch"])


def subjects(rna, meth, metadata):
    key = "case_submitter_id"
    for table in (rna, meth, metadata):
        if table[SAMPLE_COLUMNS].isna().any().any() or not table[key].is_unique:
            raise ValueError("Invalid paired subject identity")
    r = rna.loc[rna.methylation_platform.eq(HM450)].set_index(key).sort_index()
    m = meth.set_index(key).sort_index()
    meta = metadata.set_index(key).sort_index()
    for frame in (m, meta):
        pd.testing.assert_frame_equal(r.reset_index()[SAMPLE_COLUMNS],
                                      frame.reset_index()[SAMPLE_COLUMNS], check_exact=True)
    meta = meta.loc[meta.sex_at_birth.isin(stats.GROUPS), ["project_id","sex_at_birth"]]
    return meta, r.loc[meta.index], m.loc[meta.index]


def measure(folder, binding, packet, ns):
    ev.validate(packet)
    meta,r,m = subjects(ns["rna_candidate_score_table"],ns["methylation_candidate_score_table"],
                        ns["methylation_hm450_sex_metadata"])
    discovery = ns["cross_omic_candidate_pairs"].set_index(PAIR_COLUMNS[1:], verify_integrity=True)
    rows = []
    for c in packet["candidates"]:
        pair = tuple(c[k] for k in PAIR_COLUMNS[1:])
        rows.append(dict(c, direction=int(np.sign(discovery.loc[pair,"median_project_correlation"]))))
    if len(rows) != len(discovery):
        raise ValueError("Incomplete discovery")
    native = dict(packet=packet, discovery=rows, axes=ev.identity(meta.reset_index().values.tolist()),
                  fisher_scope="Independent strata, approximate normality, conditional on discovery. Nondetection does not imply equal correlations.",
                  positions="Zero-based within project and recorded sex, sorted by authenticated subject key",
                  observations=ev.observations(ns),
                  sex_project_effects=ns["methylation_sex_project_associations"].astype(object).where(
                      ns["methylation_sex_project_associations"].notna(), None).to_dict("records"))
    from . import branch_evidence
    native["matched_inputs"]=branch_evidence.signature(meta,r,m,rows)
    prior=branch_evidence.obtain(folder,binding,native)
    if prior is not None:
        native["reuse"]={k:prior[k] for k in ("policy","link","tip","attempt","preparation","native","inventory")}
    first = ev.seal(folder/"native", binding, native)
    report = prior["matched"] if prior is not None else stats.analyze(meta,r,m,rows,42)
    last = ev.seal(folder/"matched", dict(binding,native=first), report)
    return dict(native=first, matched=last)


def anchor(folder, binding):
    """Supervisor reads both complete payloads before permitting the decision cell."""
    pins = {}
    for name in ("native","matched"):
        path = folder/name
        pins[name] = ev.sha256((path/"complete.json").read_bytes()).hexdigest()
        obj = ev.load(path, dict(binding,**({"native": pins["native"]} if name=="matched" else {})),pins[name])
        if name=="native":
            ev.validate(obj["packet"])
            keys = {c["pair_sha256"] for c in obj["packet"]["candidates"]}
        elif set(obj)!=keys:
            raise ValueError("Incomplete matched evidence")
    with (folder/"supervisor.json").open("xb") as f:
        f.write(ev.encode(pins))
        f.flush()
        os.fsync(f.fileno())
    return pins


def supervisor(directory, attempt, pin):
    from .execution_runner import read_json
    from .run_policy import read_policy
    policy = read_policy(directory,pin)
    plan = read_json(directory/"configuration.json")
    authorize(policy,plan)
    state = read_json(directory/"state.json")
    row = state["notebooks"]["205"]
    a = row["attempts"][-1]
    if (state["policy"]!=pin or row["state"]!="RUNNING" or a["id"]!=attempt or a["policy"]!=pin
            or ev.identity(plan)!=policy["scope"]["plan"]):
        raise PermissionError("Foreign supervisor")
    return anchor(directory/attempt,dict(run=directory.name,attempt=attempt,stage="205",policy=pin,
                  preparation=ev.identity(a["prepared"]),rules=RULES,branch=plan["branch"]))


def disposition(native, matched, binding, pins):
    packet = native["packet"]
    ev.validate(packet)
    rows = native["discovery"]
    if ([{k:v for k,v in c.items() if k!="direction"} for c in rows]!=packet["candidates"]
            or set(matched)!={c["pair_sha256"] for c in rows} or binding["rules"]!=RULES):
        raise ValueError("Invalid signed analysis")
    labels = {}
    for c in rows:
        k = c["pair_sha256"]
        label, reason = stats.proposal(matched[k]["matched"], c["direction"])
        labels[k] = dict(status=label, reason=reason, interaction=matched[k]["interaction"]["annotation"])
    if "reuse" in native:
        from .branch_evidence import inventory
        if inventory(labels)!=native["reuse"]["inventory"]:
            raise ValueError("Eligibility disagrees with primary evidence")
    return dict(schema_version=2, binding=binding, evidence_pins=pins, dispositions=labels,
                evidence_sha256=packet["evidence_sha256"])


def read(folder, binding):
    pins = json.loads((folder/"supervisor.json").read_bytes())
    native = ev.load(folder/"native", binding, pins["native"])
    matched = ev.load(folder/"matched", dict(binding,native=pins["native"]), pins["matched"])
    return dict(decision=disposition(native, matched, binding, pins),
                candidates=native["packet"]["candidates"], native=native, matched=matched)


def apply(summary, packet, args):
    receipt = read(*active(args))
    if ev.identity(packet)!=ev.identity(receipt["native"]["packet"]):
        raise ValueError("Changed native evidence")
    labels = receipt["decision"]["dispositions"]
    status = {c["candidate_pair"]:labels[c["pair_sha256"]] for c in receipt["candidates"]}
    out = summary.copy()
    for field in ("status","reason"):
        out["sex_sensitivity_"+field] = [status[k][field] for k in out.candidate_pair]
    return out, receipt


def selected(receipt):
    return stats.PRIMARY if receipt["decision"]["binding"]["branch"]=="primary" else ("RETAINED",)


def verify(receipt, catalog, tables):
    from .phase2_programs import candidate_identities
    d = receipt["decision"]
    if (d!=disposition(receipt["native"],receipt["matched"],d["binding"],d["evidence_pins"])
            or receipt["candidates"]!=receipt["native"]["packet"]["candidates"]):
        raise ValueError("Changed classification")
    for name, obj in (("native",receipt["native"]),("matched",receipt["matched"])):
        scope = dict(d["binding"])
        if name=="matched":
            scope["native"]=d["evidence_pins"]["native"]
        if ev.identity(dict(schema=1,complete=True,binding=scope,output=ev.identity(obj)))!=d["evidence_pins"][name]:
            raise ValueError("Incompatible observation pins")
    ordered = lambda rows: sorted(rows,key=lambda x:x["pair_sha256"])
    if ordered(candidate_identities(catalog,tables))!=ordered(receipt["candidates"]):
        raise ValueError("Unmatched oriented fingerprints")
    rows = catalog.set_index("candidate_pair",verify_integrity=True)
    for c in receipt["candidates"]:
        entry = d["dispositions"][c["pair_sha256"]]
        row = rows.loc[c["candidate_pair"]]
        if (row.sex_sensitivity_status,row.sex_sensitivity_reason)!=(entry["status"],entry["reason"]):
            raise ValueError("Changed catalog")

