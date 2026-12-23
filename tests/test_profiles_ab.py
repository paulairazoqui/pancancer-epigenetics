import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from pancancer_epigenetics import matched205 as m, tumor_profile as b, platform_ab as platform
from pancancer_epigenetics import leukocyte451 as locus, method205 as a
from pancancer_epigenetics.current_evidence import identity
from test_independence import fixture
from ab_fixture import data


def test_index_schedule():
    _,(packet,meta,x,y,_)=fixture(names=("one","two"),projects=6)
    c,d=[dict(r,direction=1) for r in packet["candidates"]]
    y.loc[meta.project_id=="0","one"]=1.
    result=m.analyze(meta,x,y,[c,d],42)
    assert "insufficient" in result[c["pair_sha256"]]["matched"]
    order=meta.sample(frac=1,random_state=70).index
    assert result==m.analyze(meta.loc[order],x.loc[order],y.loc[order],[d,c],42)
    one=m.analyze(meta,x,y,[d],42)[d["pair_sha256"]]
    same=result[d["pair_sha256"]]
    assert one["matched"]==same["matched"] and one["projects"]==same["projects"]
    assert one["interaction"]["p"]==same["interaction"]["p"]
    # BY is intentionally recomputed for a different family.
    assert one["interaction"]["by"]==one["interaction"]["p"]
    ix=meta.project_id!="0"
    sliced=m.analyze(meta[ix],x[ix],y[ix],[c],42)[c["pair_sha256"]]
    assert sliced["projects"]["1"]==result[c["pair_sha256"]]["projects"]["1"]
    from unittest.mock import patch
    history=[]
    def trace(groups,streams):
        record,draws=original(groups,streams)
        history.append(draws)
        return record,draws
    original=m.project
    with patch.object(m,"project",trace):
        m.analyze(meta,x,y,[c,d],42)
    assert history[0] is None
    for i in range(1,6):
        np.testing.assert_array_equal(history[i],history[6+i])
    for group in m.GROUPS:
        np.testing.assert_array_equal(m.stream(42,"1",group).integers(8,size=(50,8)),
                                      m.stream(42,"1",group).integers(8,size=(50,8)))
    assert not np.array_equal(m.stream(42,"1","male").random(8),m.stream(42,"1","female").random(8))


def test_undefined_bootstrap_and_precision():
    r={str(i):dict(b=.6,a=.5,between=.1,female=.4,counts={"female":23,"male":22},
                   same_direction=True) for i in range(4)}
    draws=np.ones((4,1000,2))
    draws[2,0,1]=np.nan
    result=m.summarize(r,draws,1)
    assert result["valid_draws"]==999 and m.proposal(result,1)[0]=="INDETERMINATE"
    assert m.profile(np.array([.1,.1,.1,-.5]),1)["passes"]


def test_subject_identity():
    *_,meta,rna,meth,_=data()
    a.subjects(rna,meth.iloc[::-1],meta)
    with pytest.raises(AssertionError):
        a.subjects(rna,meth.assign(sample_submitter_id=meth.sample_submitter_id[::-1].values),meta)
    with pytest.raises(ValueError):
        a.subjects(rna,meth.assign(case_submitter_id="duplicate"),meta)
    with pytest.raises(PermissionError):
        a.authorize(dict(current_methods=a.RULES,decision205={}),dict(current_methods=a.RULES,branch="primary"))


def test_bridge():
    rows=[dict(pair_sha256=identity(i),rna_component=x,methylation_component=y)
          for i,(x,y) in enumerate([("A","X"),("A","Y"),("B","Y"),("C","Z")])]
    assert b.dependence(rows)==b.dependence(rows[::-1])
    assert b.dependence(rows)["counts"]["groups"]==2
    assert b.dependence(rows[:1]+rows[2:])["counts"]["groups"]==3
    with pytest.raises(ValueError):
        b.dependence(rows+rows[:1])


def test_joint_and_spline():
    rng=np.random.default_rng(12)
    frame=pd.DataFrame({k:rng.normal(size=140) for k in sum(b.BLOCKS.values(),[])})
    frame["rna_plate"]=np.arange(140)%2
    frame["methylation_plate"]=np.arange(140)%3
    frame["x"]=frame.leukocyte_fraction+rng.normal(size=140)
    frame["y"]=frame.x**2+rng.normal(size=140)*.01
    frame.loc[1,"absolute_purity"]=np.nan
    j=b.joint(frame)["joint"]
    assert j["complete"]==139 and j["full"]["df"]==130
    assert set(j["omitted"])==set(b.BLOCKS)
    assert j["contrast"]["jackknife95"] is not None
    cv=b.shape(frame)
    assert cv["gain"]>0 and len(cv["folds"])==5 and sum(f["n"] for f in cv["folds"])==140
    assert cv==b.shape(frame.iloc[::-1])
    frame["leukocyte_fraction"]=frame.absolute_purity
    assert b.joint(frame)["joint"]["status"]=="rank or df"
    frame["y"]=1.
    assert b.shape(frame)["status"]=="insufficient"


def test_hm27():
    train,holdout=list(range(8)),[8,9]
    locks=dict.fromkeys(["preprocessing","selection","fitting","orientation","recovery"],train)
    with pytest.raises(ValueError):
        platform.qualification(train+holdout,train,[7,8,9],locks)
    assert platform.qualification(train+holdout,train,holdout,dict(locks,selection=train+holdout))=="METHOD_LIMITED"
    lock=dict(qualification=platform.qualification(train+holdout,train,holdout,locks),
              arms=dict(a=True,b=True,c=True,d=False,e=True,f=True),training_receipt=identity(locks))
    out=platform.summarize(dict(a=[(100,.8)]*4,b=[(30,.01)],c=[(40,-.2)],d=[],e=[(12,.1)],f=[]),lock,identity(lock))
    assert [v["status"] for v in out.values()]==["SUPPORTED","PARTIAL","TESTED_WITHOUT_SUPPORT","METHOD_LIMITED",
                                               "INSUFFICIENT","INAPPLICABLE"]
    frame=pd.DataFrame(np.random.default_rng(3).normal(size=(30,2)))
    def recovery(new):
        inputs=[frame,new,frame,new]
        digest=identity([[x.index.tolist(),x.columns.tolist(),x.values.tolist()] for x in inputs])
        return platform.recovery(*inputs,digest)
    assert recovery(-frame[[1,0]])[0]["direction"]==-1
    assert not recovery(frame.assign(tie=frame[0]))[0]["stable"]
    with pytest.raises(ValueError):
        platform.recovery(frame,frame,frame,frame,"bad")


def test_whole_locus_family():
    rng,_,_,_,meta,rna,meth,_=data()
    x=meth[["METH_IC001"]].values.T
    y=rna[["RNA_IC081"]].values.T
    z=rng.normal(size=len(meta))
    z[1:6]=np.nan
    ctx=pd.DataFrame([dict(dict.fromkeys(locus.CONTEXT,"q"),candidate_pair=i) for i in ["a","b"]])
    memberships=pd.DataFrame(dict(probe_id=["one","one"],methylation_component=["q","q"]))
    pairs=pd.DataFrame([dict(probe_id="one",rna_gene_id_base="gene",resolved_hm450_row_index=0,
                             resolved_rna_row_index=0,n_supported_projects=5)]*2)
    family,budget=locus.universe(pairs,memberships,ctx,len(meta))
    assert len(family)==1 and budget["maximum_fits"]==2
    out=locus.evaluate(family,budget,x,y,meta,[],z).iloc[0]
    assert out.n_complete==235 and "a" in out.contexts and "b" in out.contexts
    valid=np.isfinite(z)
    design=np.column_stack([x[0],pd.get_dummies(meta.project_id,dtype=float),z])[valid]
    ref=sm.OLS(y[0,valid],design).fit(cov_type="HC3")
    assert out.hc3_standard_error==pytest.approx(ref.bse[0])
    assert out.methylation_coefficient==pytest.approx(ref.params[0])
    assert out.baseline_methylation_coefficient==pytest.approx(sm.OLS(y[0,valid],design[:,:-1]).fit().params[0])
    assert locus.evaluate(family,budget,x,y,meta,[],np.ones(len(z))).status.iloc[0]=="rank deficient"
    assert locus.evaluate(family,budget,x,y,meta,[],z*np.nan).status.iloc[0]=="insufficient"
    empty,pin=locus.universe(pairs.iloc[:0],memberships,ctx,len(meta))
    assert locus.evaluate(empty,pin,x,y,meta,[],z).empty
    with pytest.raises(ValueError):
        locus.evaluate(empty,budget,x,y,meta,[],z)
    with pytest.raises(ValueError):
        locus.universe(pairs,memberships,ctx.iloc[:0],len(meta))



def test_proposed_only():
    from pancancer_epigenetics.technical_review import proposed_exclusion
    inputs=dict(signed_rule=True,applies_to_arm=True,verified_defect=True,invalid_measurement=True)
    assert proposed_exclusion(**inputs)
    assert not proposed_exclusion(**inputs,unresolved_conflict=True)
    for field in inputs:
        assert not proposed_exclusion(**dict(inputs,**{field:False}),attenuation=1.)
