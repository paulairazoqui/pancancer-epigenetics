"""Current-arm qualifications. Descriptive evidence never removes an arm."""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t
from sklearn.preprocessing import SplineTransformer

from .current_evidence import identity
from .matched205 import corr, finite

_common = None
AXES = ("rna_component", "methylation_component")
BLOCKS = dict(composition=["absolute_purity", "leukocyte_fraction"],
              proliferation=["external_panimmune_proliferation_score"],
              technical=["gene_assigned_fraction_of_accounted", "missing_beta_fraction"],
              plate=["rna_plate", "methylation_plate"])


def dependence(rows):
    index = {row["pair_sha256"]: row for row in rows}
    if len(index) != len(rows) or len({tuple(r[a] for a in AXES) for r in rows}) != len(rows):
        raise ValueError("Repeated arm")
    links = {k: set() for k in index}
    edges = []
    for a, b in combinations(sorted(index), 2):
        shared = [x for x in AXES if index[a][x] == index[b][x]]
        if shared:
            links[a].add(b)
            links[b].add(a)
            edges.append(dict(left=a, right=b, shared=shared))
    groups = {}
    for k in sorted(index):
        if k in groups:
            continue
        todo, members = {k}, set()
        while todo:
            key = todo.pop()
            members.add(key)
            todo.update(links[key]-members)
        groups.update(dict.fromkeys(members, identity(sorted(members))))
    return dict(edges=edges, family=groups, counts=dict(
        arms=len(rows), groups=len(set(groups.values())),
        **{axis: len({r[axis] for r in rows}) for axis in AXES}))


def interval(values):
    if len(values) < 2 or not np.isfinite(values).all():
        return None
    v = np.array(values, float)
    width = t.ppf(.975, len(v)-1)*v.std(ddof=1)/np.sqrt(len(v))
    return [float(v.mean()-width), float(v.mean()+width)]


def fit(data, names):
    y = data[["x", "y"]].to_numpy(float)
    cols = [np.ones(len(y))]
    for name in names:
        for field in BLOCKS[name]:
            x = data[field]
            if name == "plate":
                x = x.astype(str)
                x = x.where(x.map(x.value_counts()) >= 10, "__RARE__")
                dummies = pd.get_dummies(x, drop_first=True, dtype=float)
                if not len(dummies.columns):
                    return {"status": "plate unestimable", "field": field}, None
                cols.extend(dummies.to_numpy().T)
            else:
                values = x.to_numpy(float)
                cols.append((values-values.mean())/(values.std() or 1.))
    matrix = np.column_stack(cols)
    beta, _, rank, sv = np.linalg.lstsq(matrix, y, rcond=None)
    df = len(y)-int(rank)
    result = dict(rank=int(rank), columns=len(cols), df=df,
                  condition=finite(sv[0]/sv[-1]) if sv[-1] else None)
    if rank != len(cols) or df <= 2:
        return dict(result, status="rank or df"), None
    res = y-matrix@beta
    ss = res.T@res
    if np.any(np.diag(ss) <= np.finfo(float).eps*((y-y.mean(0))**2).sum(0)):
        return dict(result, status="no residual variance"), None
    r = float(corr(res))
    hat = (np.linalg.qr(matrix, mode="reduced")[0]**2).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        leave = ss - res[:, :, None]*res[:, None, :]/(1-hat[:, None, None])
        loo = leave[:, 0, 1]/np.sqrt(leave[:, 0, 0]*leave[:, 1, 1])
    loo[hat >= 1-np.finfo(float).eps] = np.nan
    return dict(result, r=r, status="estimated", r2=(1-np.diag(ss)/((y-y.mean(0))**2).sum(0)).tolist()), loo


def contrast(left, right):
    a, u = left
    b, v = right
    if u is None or v is None:
        return dict(status="not estimable")
    delta = b["r"]-a["r"]
    diff = v-u
    out = dict(status="estimated", change=delta, reversed=a["r"]*b["r"] < 0,
               contribution=(np.array(b["r2"])-a["r2"]).tolist())
    if np.isfinite(diff).all():
        width = 1.96*np.sqrt(len(diff)-1)*diff.std()
        out.update(jackknife95=[float(delta-width), float(delta+width)],
                   max_deletion_shift=float(abs(diff-delta).max()))
    else:
        out.update(jackknife95=None, influence="singular deletion")
    return out


def joint(data):
    out = {}
    models = {k:[k] for k in BLOCKS}
    models.update(continuous=list(BLOCKS)[:-1], joint=list(BLOCKS))
    for model, names in models.items():
        fields = ["x", "y"] + [c for n in names for c in BLOCKS[n]]
        common = data[fields].dropna()
        item = out[model] = dict(available=len(data), complete=len(common),
                                 subjects=identity(common.index.tolist()))
        if len(common) < 30:
            item.update(status="insufficient")
            continue
        base, full = fit(common, []), fit(common, names)
        item.update(reference=base[0], full=full[0], contrast=contrast(base, full),
                    status=full[0]["status"])
        if len(names) > 1:
            item["omitted"] = {}
            for n in names:
                reduced = fit(common, [x for x in names if x != n])
                item["omitted"][n] = dict(model=reduced[0], contrast=contrast(reduced, full))
    return out


def cook(x, y):
    a = x-x.mean()
    h = 1/len(x)+a*a/(a@a)
    e = y-y.mean()-a*(a@y)/(a@a)
    mse = e@e/(len(x)-2)
    return (e**2/(2*mse))*h/np.maximum((1-h)**2, 1e-12) if mse else np.zeros(len(x))


def shape(data):
    data = data[["x", "y"]].dropna().sort_index()
    x, y = data.to_numpy(float).T
    if len(x) < 30 or not np.ptp(x) or not np.ptp(y):
        return dict(status="insufficient", n=len(x))
    influence = np.maximum(cook(x, y), cook(y, x))
    keep = influence <= 4/len(x)
    tails = np.logical_and.reduce([(v >= np.quantile(v,.01)) & (v <= np.quantile(v,.99)) for v in (x,y)])
    def subset(mask):
        return finite(corr(np.column_stack([x[mask], y[mask]]))) if mask.sum() >= 30 else None
    out = dict(n=len(x), pearson=finite(corr(np.column_stack([x, y]))),
               spearman=finite(spearmanr(x,y).statistic), cook_filtered=subset(keep),
               flagged=[identity(str(k)) for k in data.index[~keep]],
               cook_max=float(influence.max()), trimmed=subset(tails), trimmed_n=int(tails.sum()))
    folds = []
    indices = np.random.default_rng(20260811).permutation(len(x))
    for test in np.array_split(indices, 5):
        train = np.setdiff1d(indices, test)
        fit_x = x[train, None]
        if np.unique(fit_x).size < 5:
            return dict(out, status="insufficient distinct training values")
        spline = SplineTransformer(n_knots=5, degree=3, include_bias=False).fit(fit_x)
        errors = []
        for values in (x[:, None], spline.transform(x[:, None])):
            design = np.column_stack([np.ones(len(x)), values])
            beta, _, rank, _ = np.linalg.lstsq(design[train], y[train], rcond=None)
            if rank < design.shape[1]:
                return dict(out, status="singular fold")
            errors.append(float(np.mean((y[test]-design[test]@beta)**2)))
        folds.append(dict(test=identity(data.index[test].tolist()), n=len(test),
                          linear=errors[0], spline=errors[1], gain=errors[0]-errors[1]))
    return dict(out, status="estimated", folds=folds, gain=float(np.average(
        [f["gain"] for f in folds], weights=[f["n"] for f in folds])),
        descriptive95=interval([f["gain"] for f in folds]))


def build(rows, scores, covariates, loadings, parent, branch, *, platform=None):
    if branch not in ("primary", "strict") or not parent:
        raise ValueError("Invalid scope")
    if platform is None:
        platform=dict(status="METHOD_LIMITED",reason="No strict train-only lock")
    if platform["status"] not in ("METHOD_LIMITED","INSUFFICIENT","INAPPLICABLE"):
        raise ValueError("No strict claim from mixed training data")
    graph = dependence(rows)
    if not scores.index.is_unique or not covariates.index.is_unique:
        raise ValueError("Duplicate subject")
    fields = sum(BLOCKS.values(), [])
    data = scores.join(covariates[fields], how="left", validate="one_to_one").sort_index()
    if data.project_id.isna().any():
        raise ValueError("Missing project")
    groups = list(data.groupby("project_id", observed=True))
    evidence, similarities = {}, []
    for row in rows:
        key = row["pair_sha256"]
        programs = {row[a]: v for a, v in zip(AXES, ("x", "y"))}
        details = {}
        prior = (_common or {}).get(key) if branch=="strict" else None
        for project, group in groups:
            frame = group.rename(columns=programs)
            support = frame[["x","y",*fields]]
            inputs = identity([list(support.columns),[str(x) for x in support.index],
                               support.astype(object).where(support.notna(),None).values.tolist()])
            if prior is not None:
                old=prior["projects"][str(project)]
                if prior["arm"]!=row or old["input"]!=inputs:
                    raise ValueError("Incompatible 206 project support")
                details[str(project)] = old
            else:
                details[str(project)] = dict(input=inputs,shape=shape(frame), adjustment=joint(frame))
        gains = [v["shape"]["gain"] for v in details.values() if "gain" in v["shape"]]
        flags = {"conditional_on_discovery", "composition_and_technical_attribution_unresolved",
                 "HM27_internal_only", "no_technical_exclusion_rule"}
        for info in details.values():
            if info["shape"].get("flagged"):
                flags.add("influence")
            for model in info["adjustment"].values():
                if model["status"] != "estimated":
                    flags.add("incomplete_adjustment")
                if model.get("contrast", {}).get("reversed"):
                    flags.add("direction_conflict")
        if gains and min(gains) < 0 < max(gains):
            flags.add("shape_conflict")
        evidence[key] = dict(arm=row, projects=details, flags=sorted(flags),
                             gain95=interval(gains), spline_better=sum(g>0 for g in gains),
                             shape_projects=len(gains), eligibility="eligible_with_limitations",
                             hm27=platform["status"], family=graph["family"][key])
    for a,b in combinations(sorted(rows, key=lambda x:x["pair_sha256"]),2):
        entry = dict(left=a["pair_sha256"], right=b["pair_sha256"])
        for axis, table in zip(AXES, loadings):
            x,y = a[axis], b[axis]
            l,r = table[x].to_numpy(float),table[y].to_numpy(float)
            vals = [finite(corr(g[[x,y]].to_numpy(float))) for _,g in groups if len(g)>=30]
            valid = [v for v in vals if v is not None]
            entry[axis] = dict(cosine=finite((l@r)/(np.linalg.norm(l)*np.linalg.norm(r))),
                               score_median=float(np.median(valid)) if valid else None)
        similarities.append(entry)
    body = dict(schema=2, platform=platform, branch=branch, parent=parent, graph=graph, evidence=evidence,
                similarities=similarities, priority="deferred", route="eligible" if rows else "empty")
    return dict(body, sha256=identity(body))


def labels(profile, arms, parent):
    from .consensus import LABELS, PAIR_COLUMNS
    body = dict(profile)
    if (body.pop("sha256") != identity(body) or body["schema"] != 2 or body["parent"] != parent
            or not parent or body["branch"] not in ("strict","primary")):
        raise ValueError("Stale tumor evidence")
    keys = [*PAIR_COLUMNS, "pair_sha256"]
    rows = arms[keys].to_dict("records")
    if (dependence(rows) != body["graph"] or set(arms.pair_sha256)!=set(body["evidence"])
            or body["route"] != ("eligible" if rows else "empty")):
        raise ValueError("Wrong arm inventory")
    records = []
    for row in rows:
        ev = body["evidence"][row["pair_sha256"]]
        if (ev["arm"] != row or ev["family"] != body["graph"]["family"][row["pair_sha256"]]
                or not ev["flags"] or ev["eligibility"]!="eligible_with_limitations"):
            raise ValueError("Inconsistent arm")
        records.append(dict(row, structural_family=ev["family"], final_audit_status="QUALIFIED",
                            scientific_priority="DEFERRED", strict_hm27_status=ev["hm27"],
                            relationship_form="DESCRIPTIVE_ONLY", primary_limitation=";".join(ev["flags"]),
                            consensus_handling="Exploratory transcriptomic correspondence only",
                            source_provenance=profile["sha256"]))
    return pd.DataFrame(records, columns=keys+LABELS)

