"""Exploratory matched inference. No authority to issue a production disposition."""
from hashlib import sha256
import numpy as np
from scipy.optimize import brentq
from scipy.stats import t

GROUPS = ("female", "male")
MIN_K = 4
DRAWS = 1000
PRIMARY = ("RETAINED", "RETAINED_WITH_CAUTION")


def change(b, a):
    return dict(b=b, a=a, abs_b=abs(b), abs_a=abs(a), signed_change=a-b,
                absolute_change=abs(a)-abs(b), magnitude_of_change=abs(a-b),
                relative_attenuation=None if abs(b) <= np.sqrt(np.finfo(float).eps)
                else 1-abs(a)/abs(b), same_direction=bool(a*b > 0))


def profile(values, d):
    median = float(np.median(values))
    count = int(np.sum(d*values >= .10))
    fraction = float(np.mean(d*values > 0))
    return dict(median=median, absolute_median=abs(median),
                median_absolute=float(np.median(abs(values))), consistency=fraction,
                count=count, required=(len(values)+1)//2,
                passes=d*median >= .10 and fraction >= .75 and 2*count >= len(values))


def corr(x):
    y = x - x.mean(axis=-2, keepdims=True)
    denom = np.sqrt((y*y).sum(axis=-2).prod(axis=-1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip((y[..., 0]*y[..., 1]).sum(axis=-1)/denom, -1, 1)


def paired(groups):
    residuals = [x-x.mean(axis=-2, keepdims=True) for x in groups]
    return corr(np.concatenate(groups, axis=-2)), corr(np.concatenate(residuals, axis=-2))


def finite(x):
    return float(x) if np.isfinite(x) else None


def stream(seed, project, group):
    # Stable domain separation, independent of all previous pairs and strata.
    token = sha256((str(project)+"\0"+group).encode()).digest()
    entropy = [seed, *np.frombuffer(token, dtype="<u4").tolist()]
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy)))


def project(groups, streams):
    counts = [len(g) for g in groups]
    out = dict(counts=dict(zip(GROUPS, counts)))
    if min(counts) < 20:
        return dict(out, reason="group below 20"), None
    vals = np.concatenate(groups)
    indicator = np.repeat([1., 0.], counts)
    effects = [float(corr(np.column_stack([v, indicator]))) for v in vals.T]
    from .tumor_profile import cook
    out["influential_positions"] = {}
    for group, scores in zip(GROUPS, groups):
        x,y=scores.T
        if np.ptp(x) and np.ptp(y):
            out["influential_positions"][group] = np.flatnonzero(
                np.maximum(cook(x,y),cook(y,x))>4/len(x)).tolist()
    rf, rm = map(corr, groups)
    out.update(female=finite(rf), male=finite(rm), rna_sex=finite(effects[0]),
               methylation_sex=finite(effects[1]))
    if max(abs(rf), abs(rm)) < 1 and np.isfinite([rf, rm]).all():
        out.update(z=float(np.arctanh(rf)-np.arctanh(rm)),
                   variance=sum(1/(n-3) for n in counts))
    b, a = paired(groups)
    if not np.isfinite([b, a]).all():
        return dict(out, b=finite(b), a=finite(a), reason="undefined matched r"), None
    out.update(change(float(b), float(a)))
    out["between"] = float(np.prod(effects))
    draws = np.empty((DRAWS, 2))
    for block in np.array_split(draws, 20):
        samples = [g[rng.integers(n, size=(len(block), n))] for n, g, rng in zip(counts, groups, streams)]
        block[:, 0], block[:, 1] = paired(samples)
    return out, draws


def synthesis(rows):
    z, v = np.array([(r["z"], r["variance"]) for r in rows]).T
    df = len(z)-1

    def fit(tau2):
        w = 1/(v+tau2)
        mu = np.average(z, weights=w)
        return mu, w.sum(), w @ ((z-mu)**2)

    q = fit(0)[2]
    tau = 0. if q <= df else brentq(lambda x: fit(x)[2]-df, 0., 1+np.sum(z*z))
    mu, precision, residual = fit(tau)
    se = np.sqrt(max(1., residual/df)/precision)
    width = t.ppf(.975, df)*se
    return dict(k=len(rows), estimate=float(mu), se=float(se), tau2=float(tau),
                Q=float(q), I2=float(max(0., 1-df/q)) if q else 0.,
                ci=[float(mu-width), float(mu+width)], p=float(2*t.sf(abs(mu/se), df)))


def interaction(records):
    valid = {k: r for k, r in records.items() if "z" in r}
    if len(valid) < MIN_K:
        return dict(k=len(valid), annotation="SEX_INTERACTION_INSUFFICIENT")
    pooled = synthesis(list(valid.values()))
    leave = {k: synthesis([v for j, v in valid.items() if j != k]) for k in valid}
    return dict(pooled, lopo=leave, sign_changes=[k for k, x in leave.items()
                if np.sign(x["estimate"]) != np.sign(pooled["estimate"])],
                largest_shift=max(abs(x["estimate"]-pooled["estimate"]) for x in leave.values()))


def summarize(records, draws, d):
    valid = {k: r for k, r in records.items() if "same_direction" in r}
    out = dict(k=len(valid), samples=sum(sum(v["counts"].values()) for v in valid.values()))
    if not valid:
        return dict(out, insufficient="no estimable matched projects")
    b, a, between = np.array([[r[k] for r in valid.values()] for k in ("b", "a", "between")])
    out.update(baseline=profile(b, d), adjusted=profile(a, d),
               change=change(float(np.median(b)), float(np.median(a))),
               between_consistency=float(np.mean(d*between > 0)))
    if len(valid) < MIN_K:
        return dict(out, insufficient="too few matched projects")
    if len(valid) != sum("female" in r for r in records.values()):
        return dict(out, insufficient="undefined eligible correlation")
    out["lopo"] = {}
    for i, name in enumerate(valid):
        base, adj = [profile(np.delete(x, i), d) for x in (b, a)]
        out["lopo"][name] = dict(baseline=base, adjusted=adj,
                                 attenuation=base["absolute_median"]-adj["absolute_median"])
    boot = np.asarray(draws)
    out["valid_draws"] = int(np.isfinite(boot).all(axis=(0, 2)).sum())
    if out["valid_draws"] != DRAWS:
        return dict(out, insufficient="degenerate bootstrap")
    x, y = np.median(boot, axis=0).T
    out["intervals"] = {name: np.quantile(v, [.025, .975]).tolist() for name, v in
                        dict(b=x, a=y, change=y-x, attenuation=abs(x)-abs(y)).items()}
    out["direction_support"] = {k: float(np.mean(d*v > 0)) for k, v in (("b", x), ("a", y))}
    return out


def proposal(stats, d):
    """Review only. Never map these labels into legacy human receipts."""
    unknown = "INDETERMINATE"
    if "insufficient" in stats:
        return unknown, stats["insufficient"]
    if not stats["baseline"]["passes"]:
        return unknown, "matched baseline unsupported"
    ci = stats["intervals"]
    leave = list(stats["lopo"].values())
    if min(d*v for v in ci["b"]) <= 0 or any(d*r["baseline"]["median"] <= 0 for r in leave):
        return unknown, "unstable baseline"
    adjusted = stats["adjusted"]
    if adjusted["median"]*d < 0:
        return unknown, "reversal"
    stable = all(d*r["adjusted"]["median"] > 0 for r in leave)
    residual = stable and adjusted["consistency"] >= .75 and min(d*v for v in ci["a"]) > 0
    if residual:
        if adjusted["passes"]:
            return PRIMARY[0], "stable discovery-scale residual"
        return PRIMARY[1], "stable subthreshold or limited extension"
    if (ci["attenuation"][0] > 0 and max(map(abs, ci["a"])) < .10
            and all(r["attenuation"] > 0 for r in leave)
            and stats["between_consistency"] >= .75):
        return "SEX_SENSITIVE_SECONDARY", "attenuation with concordant group separation"
    return unknown, "unresolved residual or attenuation"


def by(family):
    m = len(family)
    scale = m*sum(1/i for i in range(1, m+1))
    order = sorted(family, key=lambda k: family[k]["interaction"].get("p", 1))
    q = 1.
    for rank in range(m, 0, -1):
        item = family[order[rank-1]]["interaction"]
        if "p" in item:
            q = min(q, item["p"]*scale/rank)
            item.update(by=q, annotation="SEX_INTERACTION_SUPPORTED" if q <= .05
                        else "SEX_INTERACTION_NOT_DETECTED")


def analyze(metadata, rna, methylation, candidates, seed):
    """Frames must share the authenticated subject ordering. Draw indices shared across pairs."""
    if (not metadata.index.is_unique or not metadata.columns.is_unique
            or not all(x.index.equals(metadata.index) and x.columns.is_unique for x in (rna, methylation))
            or metadata.project_id.isna().any() or not metadata.sex_at_birth.isin(GROUPS).all()):
        raise ValueError("Invalid paired axes or sex strata")
    if len({str(k) for k in metadata.project_id.unique()}) != metadata.project_id.nunique():
        raise ValueError("Ambiguous project keys")
    order = metadata.index.argsort()
    metadata = metadata.iloc[order]
    rna, methylation = rna.iloc[order], methylation.iloc[order]
    strata = [(str(k), [np.flatnonzero((metadata.project_id == k) &
                                       (metadata.sex_at_birth == sex)) for sex in GROUPS])
              for k in sorted(metadata.project_id.unique())]
    family = {}
    axes = set()
    for c in candidates:
        key = c["pair_sha256"]
        pair = c["rna_component"], c["methylation_component"]
        direction = c["direction"]
        if direction not in (-1, 1) or key in family or pair in axes:
            raise ValueError("Ambiguous pair or orientation")
        axes.add(pair)
        values = np.column_stack([rna[pair[0]], methylation[pair[1]]]).astype(float)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite score")
        records, draws = {}, []
        for name, indices in strata:
            streams = [stream(seed, name, sex) for sex in GROUPS]
            records[name], boot = project([values[i] for i in indices], streams)
            if boot is not None:
                draws.append(boot)
        family[key] = dict(projects=records, matched=summarize(records, draws, direction),
                           interaction=interaction(records))
    by(family)
    return family

