"""Internal platform diagnostics. Strict summaries require a disjoint pre-holdout lock."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import norm, false_discovery_control
from .current_evidence import identity


def qualification(samples, training, test, fitted):
    train, holdout = set(training), set(test)
    if (train & holdout or len(train)!=len(training) or len(holdout)!=len(test)
            or train|holdout!=set(samples) or len(samples)!=len(set(samples))):
        raise ValueError("Platform subject leakage or missing subjects")
    if not holdout:
        return "INAPPLICABLE"
    if not train:
        return "INSUFFICIENT"
    if set(fitted)!={"preprocessing","selection","fitting","orientation","recovery"}:
        raise ValueError("Missing provenance")
    if any(set(v)-set(samples) or not len(v) for v in fitted.values()):
        raise ValueError("Unbound platform subjects")
    return "METHOD_LIMITED" if any(set(v)-train for v in fitted.values()) else "LOCK_REQUIRED"


def recovery(old_scores, scores, old_loadings, loadings, pin):
    frames = (old_scores,scores,old_loadings,loadings)
    if (any(not t.index.is_unique or not t.columns.is_unique or not np.isfinite(t.values).all() for t in frames)
            or not old_scores.index.equals(scores.index) or not old_scores.columns.equals(old_loadings.columns)
            or not scores.columns.equals(loadings.columns)):
        raise ValueError("Unaligned training axes")
    if pin != identity([[x.index.tolist(),x.columns.tolist(),x.values.tolist()] for x in frames]):
        raise ValueError("Changed recovery inputs")
    ids = old_loadings.index.intersection(loadings.index)
    if len(ids)==0 or scores.shape[1]<max(2,old_scores.shape[1]):
        return None
    def unit(x):
        n = np.linalg.norm(x,axis=0)
        if (n==0).any():
            raise ValueError("Degenerate component")
        return x/n
    a,b=old_scores.values,scores.values
    r=unit(a-a.mean(0)).T@unit(b-b.mean(0))
    cos=unit(old_loadings.loc[ids].values).T@unit(loadings.loc[ids].values)
    metric=np.sqrt(abs(r*cos))
    out={}
    for i,j in zip(*linear_sum_assignment(-metric)):
        best,second=np.sort(metric[i])[-2:][::-1]
        out[old_scores.columns[i]]=dict(match=scores.columns[j],direction=int(np.sign(r[i,j])),
            r=float(r[i,j]),cosine=float(cos[i,j]),margin=float(best-second),common=len(ids),
            stable=bool(metric[i,j]==best and abs(r[i,j])>=.70 and abs(cos[i,j])>=.40
                        and best>=.55 and best-second>=.05))
    return out


def summarize(family, lock, pin):
    """Input correlations aligned to the discovery sign. Never called for mixed-reference 205."""
    if (identity(lock)!=pin or lock["qualification"]!="LOCK_REQUIRED"
            or set(family)!=set(lock["arms"]) or not lock["training_receipt"]):
        raise PermissionError("Unverified holdout design")
    result={}
    for key,projects in family.items():
        if not lock["arms"][key]:
            result[key]=dict(status="METHOD_LIMITED")
            continue
        data=[(n,r) for n,r in projects if n>=30 and r is not None]
        if not data:
            result[key]=dict(status="INSUFFICIENT" if projects else "INAPPLICABLE")
            continue
        n,r=np.array(data).T
        if not np.isfinite([n,r]).all() or np.any(abs(r)>1):
            raise ValueError("Invalid projection")
        z=np.arctanh(np.clip(r,-.999999,.999999))
        w=n-3
        q=w@((z-np.average(z,weights=w))**2)
        c=w.sum()-w@w/w.sum()
        tau=max(0.,(q-len(z)+1)/c) if c>0 else 0.
        weights=1/(1/w+tau)
        mu=np.average(z,weights=weights)
        se=1/np.sqrt(weights.sum())
        rng=np.random.default_rng(42004)
        medians=np.concatenate([np.median(r[rng.integers(len(r),size=(500,len(r)))],1) for _ in range(40)])
        result[key]=dict(k=len(n),median=float(np.median(r)),positive=float((r>0).mean()),
            median_ci=np.quantile(medians,[.025,.975]).tolist(),tau2=float(tau),Q=float(q),
            r=float(np.tanh(mu)),ci=np.tanh([mu-1.96*se,mu+1.96*se]).tolist(),p=float(norm.sf(mu/se)))
    if result:
        adjusted=false_discovery_control([v.get("p",1.) for v in result.values()],method="bh")
        for v,q in zip(result.values(),adjusted):
            if "p" in v:
                v["q"]=float(q)
                v["contradictory"]=v["median"]<0 and v["positive"]<=.4
                v["status"]=("SUPPORTED" if q<=.05 else "PARTIAL") if (
                    v["median"]>0 and v["positive"]>=.60) else "TESTED_WITHOUT_SUPPORT"
    return result

