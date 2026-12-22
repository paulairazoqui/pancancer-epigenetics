"""Small deterministic input adapters for the supervised continuation rehearsal."""
import json
import numpy as np
import pandas as pd

from test_shared_loadings import inputs
from pancancer_epigenetics import method205 as a, tumor_profile as b, current_evidence as ev
from pancancer_epigenetics import phase4_handoff as h, consensus, leukocyte451 as locus
from pancancer_epigenetics import phase2_programs as programs
from pancancer_epigenetics.execution_runner import read_json, write_json
from pathlib import Path


def data():
    _,robust,tumor,cell=inputs(1,32)
    rng=np.random.default_rng(327)
    n=240
    subjects=pd.DataFrame(dict(final_sample_column_index=range(n),case_submitter_id=[f"s{i}" for i in range(n)],
                               sample_submitter_id=[f"t{i}" for i in range(n)],project_id=np.arange(n)//48,
                               methylation_platform=programs.HM450))
    subjects.project_id=subjects.project_id.astype(str)
    meta=subjects.assign(sex_at_birth=np.where(np.arange(n)%2,"male","female"))
    x=rng.normal(size=n)
    rna=subjects.assign(RNA_IC081=x)
    meth=subjects.assign(METH_IC001=x+.2*rng.normal(size=n))
    probes=pd.DataFrame({key:range(32) for key in programs.PROBE_COLUMNS})
    probes["METH_IC001"]=rng.normal(size=32)
    tumor["matrix_row_index"]=range(32)
    return rng,robust,tumor,cell,meta,rna,meth,probes


def prepare(args):
    rng,robust,tumor,cell,meta,rna,meth,probes=data()
    pairs=pd.DataFrame([dict(candidate_pair="new",rna_component="RNA_IC081",
                             methylation_component="METH_IC001",median_project_correlation=.8)])
    packet=programs.decision_evidence(pairs,pd.DataFrame(),pd.DataFrame(),pd.DataFrame(),
                                     (rna,meth,tumor,probes),{"fixture":True})
    ns=dict(rna_candidate_score_table=rna,methylation_candidate_score_table=meth,
            methylation_hm450_sex_metadata=meta,cross_omic_candidate_pairs=pairs,
            methylation_sex_project_associations=pd.DataFrame(),
            methylation_chromosome_names=["chrX"],methylation_hm450_ica_component_names=["METH_IC001"],
            selected_probe_chromosome_fractions={"chrX":.2},methylation_ica_chromosome_power_fraction=np.array([[.3]]),
            candidate_methylation_components=["METH_IC001"],sex_sensitivity_metadata=meta,
            rna_candidate_scores_sex=rna,methylation_candidate_scores_sex=meth,
            cross_omic_candidate_project_correlations=pairs)
    a.measure(*a.active(args),packet,ns)


def stage(path,n):
    root=Path(path)
    def read(k):
        return read_json(root/f"work/step{k}.json")
    result=compute(n,read)
    write_json(root/f"work/step{n}.json",result)


def compute(n,read):
    rng,robust,tumor,cell,meta,rna,meth,probes=data()
    proof=read(205)
    d=proof["decision"]
    branch=d["binding"]["branch"]
    arms=pd.DataFrame(proof["candidates"])
    entry=d["dispositions"][arms.pair_sha256.iloc[0]]
    a.verify(proof,arms.assign(sex_sensitivity_status=entry["status"],sex_sensitivity_reason=entry["reason"]),
             (rna,meth,tumor,probes))
    assert entry["status"] in a.selected(proof)
    if n==206:
        scores=rna.assign(METH_IC001=meth.METH_IC001).set_index("case_submitter_id")
        cov=pd.DataFrame({k:rng.normal(size=len(scores)) for k in sum(b.BLOCKS.values(),[])},index=scores.index)
        return b.build(proof["candidates"],scores,cov,(tumor,probes),ev.identity(d),branch)
    labels=b.labels(read(206),arms,ev.identity(d))
    if n==451:
        context=pd.DataFrame(read(401)["context"])
        pairs=pd.DataFrame([dict(probe_id="p",rna_gene_id_base="g",resolved_hm450_row_index=0,
                                 resolved_rna_row_index=0,n_supported_projects=5)])
        family,budget=locus.universe(pairs,context[["methylation_component"]].assign(probe_id="p"),
                                     context,len(meta))
        measured=locus.evaluate(family,budget,meth[["METH_IC001"]].values.T,rna[["RNA_IC081"]].values.T,
                                meta,[],rng.normal(size=len(meta)))
        assert measured.status.tolist()==["estimated"]
        return dict(branch=branch,pairs=len(measured),budget=budget)
    bundle,x,y=h.comparison(arms,robust,tumor,cell,draws=199)
    mapping,pairs,summary,linked,info=bundle
    if n==400:
        return dict(summary=summary.to_json(),info=info)
    assert read(400)["summary"]==summary.to_json() and info["supported"]==1
    annotated=consensus.annotate(linked,labels,arms)
    systems={}
    for side,key,native,weights in [("tumor","case_submitter_id",rna,x),("cell_line","ModelID",None,y)]:
        if native is None:
            native=pd.DataFrame({key:["l"+str(i) for i in range(12)],y.columns[0]:rng.normal(size=12)})
        expr=pd.DataFrame(rng.normal(size=(len(native),len(mapping))),index=native[key],columns=mapping.gene_symbol)
        systems[side]=(native[[key]],native,expr)
    release=consensus.construct(summary,annotated,mapping,x,y,tumor,cell,systems,robust)
    return dict(context=release[4].to_dict("records"),catalog=release[0].to_dict("records"))

