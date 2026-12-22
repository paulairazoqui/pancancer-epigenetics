"""Disposable scientific fixtures. Only selected code cells execute."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy.stats import mannwhitneyu

from pancancer_epigenetics import secondary as s, consensus, locus_support
from pancancer_epigenetics.analysis_parameters import align_program_columns, attribution_column


def run(n, indices, env):
    nb = next(Path("notebooks").glob(f"*/{n}_*.ipynb"))
    cells = json.loads(nb.read_bytes())["cells"]
    env.update(sm=sm,pd=pd, np=np, secondary=s, locus_support=locus_support,
               display=lambda *args: None, align_program_columns=align_program_columns,
               attribution_column=attribution_column)
    for i in indices:
        if cells[i]["cell_type"] == "code":
            exec(compile("".join(cells[i]["source"]), f"{n} cell {i}", "exec"), env)


@pytest.mark.parametrize("k", [0, 1, 2, 4])
def test_transport(k):
    ids = [f"L{i}" for i in reversed(range(k))]
    genes = list("abcde")[:k+1]
    cat = pd.DataFrame(dict(consensus_program_id=ids, tumor_rna_axis=ids, cell_line_program=ids,
                            orientation_multiplier=-1, tumor_arm_count=1))
    for f in consensus.FLAGS:
        cat["cell_line_"+f] = False
    weights = cat.merge(pd.DataFrame(dict(gene_symbol=genes)), how="cross")
    weights["consensus_weight"] = -0.2
    arms = cat.assign(candidate_pair=ids, rna_component=ids, methylation_component=ids,
                      pair_sha256="digest")
    for f in consensus.LABELS:
        arms[f] = "reviewed"
    cell = pd.DataFrame([[1.0]*k], columns=ids).assign(ModelID="a")[["ModelID", *ids]]
    tumor = cell.rename(columns={"ModelID":"case_submitter_id"})
    bundle = (cat, weights, tumor, cell, arms, dict(catalog_order=ids, gene_axis=genes,
              state="constructed" if k else "no_supported_events"))
    assert s.check_release(bundle) == bool(k)
    if k:
        for table, col, bad in [(cat,"consensus_program_id","stale"), (weights,"orientation_multiplier",1),
                                (cell,ids[0],np.inf), (arms,"rna_component","different")]:
            old = table.at[0,col]
            table.at[0,col] = bad
            with pytest.raises(ValueError):
                s.check_release(bundle)
            table.at[0,col] = old


@pytest.mark.parametrize("supported", [2, 3])
def test_pair_specific_projects(supported):
    axis = pd.DataFrame(dict(project_id=np.repeat(list("ABCD"),20),
                             final_sample_column_index=np.arange(80)))
    x = np.tile(np.arange(80, dtype=float), (2,1))
    y = 2*x + np.sin(x)
    x[0,60] = np.nan
    y[0,61:] = -500
    y[1,:20] = 1
    if supported == 2:
        y[:,20] = np.nan
    pairs = pd.DataFrame(dict(probe_id=["p","q"],rna_gene_id_base=["g","h"],
                              resolved_hm450_row_index=[0,1],resolved_rna_row_index=[0,1]))
    env = dict(cpg_gene_support_candidates=pairs, hm450_sample_index=axis,
               resolved_hm450_m_values=x,resolved_rna_logcpm=y)
    from pancancer_epigenetics import leukocyte451
    env["strong_loading_cpg_memberships"] = pd.DataFrame(
        dict(probe_id=pairs.probe_id, methylation_component="synthetic"))
    env["release"] = [None]*4 + [pd.DataFrame([dict.fromkeys(leukocyte451.CONTEXT, "synthetic")])]
    run(451, range(36,50), env)
    results = env["primary_model_results"]
    if supported == 2:
        assert results.empty and env["lopo_results"].empty
        return
    assert results.n_complete.tolist() == [60,60]
    assert results.n_supported_projects.tolist() == [3,3]
    assert env["lopo_results"].n_complete.tolist() == [40]*6
    assert env["recurrence_summary"].cross_project_recurrent.all()
    assert env["within_project_results"].project_id.tolist() == list("ABCBCD")
    design = np.column_stack([np.ones(60), np.repeat([0,1,0],20), np.repeat([0,0,1],20), x[0,:60]])
    inv = np.linalg.inv(design.T @ design)
    beta = inv @ design.T @ y[0,:60]
    err = y[0,:60] - design @ beta
    se = np.linalg.norm((inv @ design.T)[-1] * err / (1-np.diag(design @ inv @ design.T)))
    np.testing.assert_allclose([results.methylation_coefficient[0],results.hc3_standard_error[0]],
                               [beta[-1],se])
    cov = np.cos(np.arange(80))
    cov[79] = np.nan
    sensitivity = locus_support.fit_family(env["primary_fdr_associations"],x,y,axis,[],"purity",cov)
    assert sensitivity.probe_id.tolist() == ["p"]


def test_sample_and_probe_identity():
    axis = pd.DataFrame(dict(project_id=["A","A"],final_sample_column_index=[0,1],
                             case_submitter_id=["c","d"],sample_submitter_id=["s","t"]))
    with pytest.raises(AssertionError):
        locus_support.sample_axis(axis,axis.iloc[::-1])
    with pytest.raises(pd.errors.MergeError):
        run(451,[55],dict(probe_mapping=pd.DataFrame(dict(probe_id=["a","a"],
            matrix_row_index=[1,2],representation="hm27")),
            primary_fdr_associations=pd.DataFrame(dict(probe_id=["a"]))))


def test_rank_and_adjustment():
    df = pd.DataFrame(dict(consensus_program_id="X", gene_symbol=list("abcd"),
                           consensus_weight=[-3,1,1,2],tumor_loading=[-3,1,1,2],
                           cell_line_loading=[3,-1,-1,-2],orientation_multiplier=-1))
    env = dict(mannwhitneyu=mannwhitneyu,consensus_gene_weights=df,N_PERMUTATIONS=8)
    run(403,[20,21],env)
    run(404,[16],env)
    ranks=env["ranked_consensus_gene_weights"]
    np.testing.assert_allclose(ranks.consensus_abs_rank_percentile, [1,1/6,1/6,2/3])
    result=env["evaluate_rank_enrichment"](ranks,{"a"},np.random.default_rng(403))
    draws=np.random.default_rng(403).integers(4,size=8)
    assert result["empirical_p_value"] == (1+sum(draws==0))/9
    u,p,e=env["test_rank_enrichment"](df,{"a","b"})
    assert (u,e)==(0.5,-0.75) and 0<p<=1
    np.testing.assert_allclose(s.adjust([.03,.01,.9])[1],[.045,.03,.9])
    assert not s.adjust([])[0].size
    with pytest.raises(ValueError):
        s.adjust([.05,np.nan])


def test_platform_and_screen_overlap():
    a=pd.DataFrame(dict(ModelID=["a","b"],OncotreeLineage=["L","L"]))
    b=a.assign(ModelID=["b","c"])
    assert set(s.platform_overlap(a,b).membership)=={"shared","RNAi_only","CRISPR_only"}
    with pytest.raises(ValueError):
        s.platform_overlap(a,b.assign(OncotreeLineage="M"))
    rows=pd.DataFrame(dict(gdsc_drug_id=7,primary_evaluable=True,external_primary_models=2,
        external_resource=["CTRP","PRISM"],gdsc_model_ids='["a"]',
        external_model_ids=['["a","b"]','["b","c"]']))
    result=s.resource_overlap(rows,{"a","b"})
    assert result.discovery_shared.tolist()==[2,1,1,1]
    assert result.shared_with_other_primary.tolist()==[1]*4


@pytest.mark.parametrize("k,n",[(1,0),(1,120),(3,120)])
def test_conditional_folds(k,n):
    rng=np.random.default_rng(15)
    ids=[f"F{i}" for i in range(k)]
    data=pd.DataFrame(rng.normal(size=(n,k)),columns=ids)
    data=data.assign(DRUG_ID=7, ModelID=[str(i) for i in range(n)],
        OncotreeLineage=np.repeat(list("ABC"),n//3),
        response_value=data.F0+rng.normal(size=n)*.1)
    env=dict(gdsc_modeling=data,PROGRAM_COLUMNS=ids,program_ids=ids)
    run(601,[1,*range(7,34)],env)
    env.update(assessment_partitions=env["cv_partitions"],drug_level_results=env["primary_drug_summary"])
    assert len(env["primary_oof_predictions"])==5*n
    env["program_biological_context"]=pd.DataFrame()
    run(602,[*range(4,21),*range(29,34),36],env)
    assert "reconstruction_residual" in env["oof_program_attributions_output"]
    if n:
        train,test=data.iloc[::2],data.iloc[1::2]
        fn=env["fit_predict_primary_fold"]
        a=fn(train,test,True)
        b=fn(train,test.assign(response_value=-9999),True)
        assert a[1]==b[1]
        np.testing.assert_array_equal(a[0].prediction_program,b[0].prediction_program)
        env["primary_program_fold_parameters"].loc[0,"train_mean_F0"]+=1
        with pytest.raises(AssertionError):
            run(602,[4],env)





@pytest.mark.parametrize("n", [0,120])
def test_raw_outcomes_and_drug_family(n):
    rng=np.random.default_rng(713)
    native=pd.DataFrame(dict(ModelID=[str(i) for i in range(n)],DRUG_ID=7,
                             LN_IC50=rng.normal(42,size=n)))
    scores=native[["ModelID"]].assign(A=rng.normal(size=n), B=rng.normal(size=n),
                                      OncotreeLineage=np.repeat(list("ABC"),n//3))
    universe=native[["DRUG_ID","ModelID"]].assign(OncotreeLineage=scores.OncotreeLineage)
    env=dict(observed_pairs=native, gdsc_primary_universe=universe,phase6_score_universe=scores,
             program_ids=["B","A"],PROGRAM_COLUMNS=["B","A"],
             gdsc_eligibility=pd.DataFrame(dict(DRUG_ID=[7],eligible=[bool(n)])))
    run(600,range(40,49),env)
    np.testing.assert_array_equal(env["gdsc_primary_universe"].response_value,native.LN_IC50)
    assert len(env["gdsc_primary_associations_with_lolo"])==(2 if n else 0)


@pytest.mark.parametrize("included",[True,False])
def test_annotation_families(tmp_path,monkeypatch,included):
    monkeypatch.setattr(s,"Paths",type("TestPaths",(),dict(root=tmp_path)))
    genes=[f"G{i}" for i in range(20)]
    weights=pd.DataFrame(dict(gene_symbol=genes,consensus_weight=range(20),consensus_program_id="P"))
    env=dict(consensus_program_ids=["P"],program_sort_key=lambda key:key,consensus_gene_universe=weights, MIN_GENE_SET_SIZE=10,MAX_GENE_SET_SIZE=500,
             annotation_gene_sets={"HALLMARK":{"a":set(genes[:10 if included else 9]), "b":{"unmapped"}}},
             ANNOTATION_COLLECTIONS={"HALLMARK":{"analysis_tier":"primary"}},
             ranked_consensus_gene_weights=weights,mannwhitneyu=mannwhitneyu,FDR_ALPHA=.05)
    run(404,[13,*range(16,25)],env)
    assert env["membership"].mapped.tolist()==[10 if included else 9,0]
    result=env["annotation_results"]
    assert len(result)==int(included)
    if included:
        assert result.rank_biserial.item()==-1 and result.p_value.item()==result.q_value.item()


def test_platform_categories():
    table=pd.DataFrame(dict(hypothesis_membership=["both"]*3+["left_only"],
            crispr_fdr_significant=[True,True,False,True], rnai_fdr_significant=[True,True,False,None],
            crispr_effect_direction=["a"]*4,rnai_effect_direction=["a","b","b",None]))
    run(502,[23,24],dict(integrated_primary_map=table,STRONGER_DEPENDENCY_DIRECTION="a",
                         WEAKER_DEPENDENCY_DIRECTION="b"))
    assert table.cross_platform_evidence_category.tolist()==[
        "concordant_putative_vulnerability","directionally_discordant",
        "non_significant_both","not_cross_platform_comparable"]


@pytest.mark.parametrize("number",[500,501])
def test_empty_platform(number):
    env=dict(consensus_program_ids=["Z"],PRIMARY_COV_TYPE="HC3",PRIMARY_FDR_METHOD="fdr_bh",
             PRIMARY_FDR_ALPHA=.05,PRIMARY_TEST_COUNT=0,PRIMARY_HYPOTHESIS_COUNT=0,
             primary_hypothesis_family=pd.DataFrame(columns=["consensus_program_id","gene_label"]),
             rnai_analysis_models=pd.DataFrame(columns=["Z"]),eligible_crispr_genes=[],
             shared_consensus_analysis=pd.DataFrame(columns=["Z"]))
    run(number,range(25,29) if number==500 else range(15,19),env)
    result=env["primary_crispr_associations" if number==500 else "primary_rnai_associations"]
    assert result.empty and "fdr_q_value" in result


def test_plan_receipt_and_companions():
    from pancancer_epigenetics.execution_runner import Runner
    plan=json.loads(Path("config/definitive_execution.json").read_bytes())
    reg=json.loads(Path("config/artifact_registry.json").read_bytes())["artifacts"]
    runner=Runner(Path.cwd(),plan,Path("disposable"),"fixture")
    graph=runner.graph(reg)
    rule=runner.spec("402")["nonexecution"]["empty_consensus"]
    assert set(rule["parents"])==graph["402"][1]
    assert len(rule["consequences"])==12
    for line in rule["consequences"]:
        n=line.split()[0]
        assert rule["evidence"] in graph[n][1]
        if n in ("404","451","502","603"):
            assert runner.spec(n)["outputs"]






@pytest.mark.parametrize("size", [9,10])
def test_epifactors_class_floor(size):
    env={}
    run(403,[8],env)
    assert (env["MIN_SET_SIZE"],env["N_PERMUTATIONS"],env["RANDOM_SEED"])==(10,10000,403)
    classes=env["PRIMARY_REGULATOR_CLASSES"]
    assert len(classes)==6
    genes=[f"gene{i}" for i in range(11)]
    annotations=pd.DataFrame([(genes[0],token) for spec in classes.values()
        for token in spec["tokens"] or []], columns=["gene_symbol","annotation"])
    env.update(epifactors_gene_annotations=pd.DataFrame(dict(gene_symbol=genes)),
               epifactors_function_annotations=annotations,
               epifactors_modification_annotations=annotations,
               consensus_gene_symbols=set(genes[:size]),consensus_program_ids=["P"],
               consensus_gene_weights=pd.DataFrame(dict(consensus_program_id="P",
                  gene_symbol=genes[:size],tumor_loading=np.arange(size),
                  cell_line_loading=np.arange(size),orientation_multiplier=1,
                  consensus_weight=np.arange(size))), N_PERMUTATIONS=6)
    run(403,[13,20,21,22,23,24,25],env)
    assert len(env["primary_enrichment_results"])==int(size==10)
    assert len(env["descriptive_primary_results"])==6-int(size==10)


def test_drug_eligibility_boundaries():
    ids=[f"M{i}" for i in range(120)]
    pairs=pd.DataFrame([(drug,m) for drug,count in enumerate([99,100,101,120])
                        for m in ids[:count]],columns=["DRUG_ID","ModelID"])
    env=dict(gdsc_drug_models=pairs,
             phase6_score_universe=pd.DataFrame(dict(ModelID=ids,OncotreeLineage=np.repeat(list("ABC"),40))),
             ctrp_primary_response=pairs.iloc[:0].rename(columns={"DRUG_ID":"master_cpd_id"}),
             prism_cross_resource_compounds=pd.DataFrame(columns=["prism_broad_id","primary_prism_screen"]),
             prism_drug_models=pd.DataFrame(columns=["depmap_id","screen_id","broad_id"]))
    run(600,[36],env)
    assert env["gdsc_eligibility"].eligible.tolist()==[False,True,True,True]
    assert env["prism_eligibility"].empty and env["ctrp_eligibility"].empty


def test_pair_specific_hm27(tmp_path):
    import h5py
    axis=pd.DataFrame(dict(project_id=np.repeat(list("ABCD"),20),final_sample_column_index=np.arange(80)))
    x=np.tile(np.arange(80,dtype=float),(2,1))
    y=2*x+np.sin(x)
    y[0,60:]=1000
    y[1,0]=np.nan
    path=tmp_path/"axes.h5"
    with h5py.File(path,"w") as f:
        f["logcpm"]=np.vstack([np.zeros(80),y[0],np.zeros(80),y[1]])
    env=dict(h5py=h5py,hm27_covered_fdr_associations=pd.DataFrame(dict(probe_id=["a","b"],
        rna_gene_id_base=["g","h"],resolved_rna_row_index=[0,1],methylation_coefficient=2.)),
        resolved_rna_gene_index=pd.DataFrame(dict(rna_logcpm_row_index=[1,3])),
        hm27_covered_cpg_index=pd.DataFrame(dict(probe_id=["a","b"])),
        hm27_sample_index=axis,hm27_rna_column_indices=np.arange(80),
        rna_expression_path=path,hm27_covered_m_values=x,support_ledger=[])
    run(451,[62,63,65],env)
    assert env["hm27_sensitivity_results"].n_complete.tolist()==[60,60]
    assert env["hm27_sensitivity_results"].direction_preserved.all()


