"""Paired fixed-project HC3 sensitivity on the complete eligible locus family."""
import json
import numpy as np
import pandas as pd

from .current_evidence import identity
from .locus_support import estimates

KEY = ["probe_id","rna_gene_id_base"]
ROWS = ["resolved_hm450_row_index","resolved_rna_row_index"]
CONTEXT = ["candidate_pair","methylation_component","consensus_program_id","primary_limitation",
           "structural_family","consensus_handling","source_provenance"]


def universe(pairs, memberships, context, n):
    required = KEY+ROWS+["n_supported_projects"]
    if (pairs[required].isna().any().any() or context[CONTEXT].isna().any().any()
            or memberships[["probe_id","methylation_component"]].isna().any().any()
            or (pairs.n_supported_projects<3).any()):
        raise ValueError("Invalid family or missing context")
    rows = pairs[required].drop_duplicates().sort_values(KEY).reset_index(drop=True)
    if rows.duplicated(KEY).any():
        raise ValueError("Conflicting duplicate")
    links = memberships[["probe_id","methylation_component"]].drop_duplicates().merge(
        context[CONTEXT], on="methylation_component", how="left",validate="many_to_many")
    if links.isna().any().any() or not set(rows.probe_id)<=set(links.probe_id):
        raise ValueError("Unbound CpG")
    notes = {k:json.dumps(x[CONTEXT].drop_duplicates().sort_values(CONTEXT).to_dict("records"),
                          sort_keys=True) for k,x in links.groupby("probe_id")}
    rows["contexts"] = rows.probe_id.map(notes)
    budget = dict(unique_pairs=len(rows),maximum_fits=2*len(rows),maximum_pair_subjects=len(rows)*n,
                  block_size=32,sha256=identity(rows.to_dict("records")))
    return rows,budget


def fit(x,y,z,axis,key,ledger):
    groups = axis.project_id.to_numpy()
    complete = np.isfinite(x)&np.isfinite(y)&np.isfinite(z)
    mask = np.zeros(len(x),bool)
    supported = 0
    for project,ids in axis.groupby("project_id",observed=True).indices.items():
        ix = ids[complete[ids]]
        status = ("below_20" if len(ix)<20 else "constant_methylation" if not np.ptp(x[ix])
                  else "constant_expression" if not np.ptp(y[ix]) else "supported")
        if status=="supported":
            mask[ix]=True
            supported+=1
        ledger.append(dict(**key,analysis="leukocyte",project_id=project,available=len(ids),
                           complete=len(ix),status=status))
    out = dict(key,n_complete=int(mask.sum()),n_supported_projects=supported,
               available=len(x),complete_before_project_filter=int(complete.sum()))
    if supported<3:
        return dict(out,status="insufficient")
    indicators = pd.get_dummies(groups[mask],dtype=float).to_numpy()
    X = np.column_stack((x[mask],indicators))
    Y = y[mask]
    slopes = []
    for label,design in [("baseline",X),("adjusted",np.column_stack((X,z[mask])))]:
        if len(Y)<=design.shape[1] or np.linalg.matrix_rank(design)!=design.shape[1]:
            return dict(out,status="rank deficient")
        q,r = np.linalg.qr(design,mode="reduced")
        beta = np.linalg.solve(r,q.T@Y)
        h = (q*q).sum(1)
        if (h>=1).any():
            return dict(out,status="unit leverage")
        influence = np.linalg.solve(r,q.T)[0]*(Y-design@beta)/(1-h)
        se = float(np.linalg.norm(influence))
        b = float(beta[0])
        if not np.isfinite([se,b]).all():
            raise ValueError("Invalid HC3 result")
        slopes.append((b,influence))
        fields = dict(methylation_coefficient=b,hc3_standard_error=se,
                      ci_95_lower=b-1.959963984540054*se,ci_95_upper=b+1.959963984540054*se)
        out.update({("baseline_" if label=="baseline" else "")+k:v for k,v in fields.items()})
    (b,u),(a,v) = slopes
    se = float(np.linalg.norm(v-u))
    return dict(out,status="estimated",change=a-b,change_se=se,
                change_low=a-b-1.959963984540054*se,change_high=a-b+1.959963984540054*se,
                direction_preserved=bool(b*a>0),magnitude_ratio_to_primary=None)


def evaluate(rows,budget,x,y,axis,ledger,z):
    if (budget["sha256"]!=identity(rows.to_dict("records")) or len(rows)!=budget["unique_pairs"]
            or x.shape[1]!=len(axis) or y.shape[1]!=len(axis) or np.shape(z)!=(len(axis),)
            or axis.project_id.isna().any() or not axis.final_sample_column_index.is_unique):
        raise ValueError("Changed locus inventory or axis")
    output = []
    for offset in range(0,len(rows),32):
        for row in rows.iloc[offset:offset+32].itertuples(index=False):
            ix,iy = row.resolved_hm450_row_index,row.resolved_rna_row_index
            if not (0<=ix<len(x) and 0<=iy<len(y) and int(ix)==ix and int(iy)==iy):
                raise ValueError("Invalid feature axis")
            a,b = x[int(ix)].astype(float),y[int(iy)].astype(float)
            if np.isinf(a).any() or np.isinf(b).any() or np.isinf(z).any():
                raise ValueError("Infinite measurement")
            result = fit(a,b,z,axis,dict(probe_id=row.probe_id,rna_gene_id_base=row.rna_gene_id_base),ledger)
            output.append(dict(result,contexts=row.contexts))
    extra = ["available","complete_before_project_filter","status","contexts","baseline_methylation_coefficient",
             "baseline_hc3_standard_error","baseline_ci_95_lower","baseline_ci_95_upper","change","change_se",
             "change_low","change_high"]
    return pd.DataFrame(output,columns=[*estimates([],"leukocyte").columns,*extra])

