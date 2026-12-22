"""Method-bound dry run only. No human receipts, execution rights or registry writes."""
from hashlib import sha256
import re

from . import current_evidence as ev
from . import matched205 as stats

METHOD = dict(version="205-review-1", draws=stats.DRAWS, minimum_projects=stats.MIN_K,
              rng="PCG64", seed=42, magnitude=.10, consistency=.75, extension=.50,
              interaction="Fisher-PM-mKH-BY-0.05", production=False)


FIXED = ("run", "implementation", "method", "runtime", "raw", "source")


def binding(policy, pin, current):
    # The caller must construct current independently from authenticated preparation.
    if (ev.identity(policy) != pin or policy != dict(current_methods=METHOD, scope={k: current[k] for k in FIXED})
            or set(current) != {"run", "attempt", "implementation", "method", "runtime",
                                "raw", "inputs", "source", "parents"}
            or not current["run"] or not current["attempt"]
            or not all(re.fullmatch("[0-9a-f]{64}", v) for k, v in current.items()
                       if k not in ("run", "attempt"))):
        raise PermissionError("Incompatible review scope")
    return dict(current, policy=pin)


def frame_hash(frame):
    return ev.identity([frame.index.tolist(), frame.columns.tolist(),
                        [str(d) for d in frame.dtypes], frame.to_numpy().tolist()])


def inputs(packet, metadata, rna, methylation, directions):
    return ev.identity([ev.validate(packet), frame_hash(metadata), frame_hash(rna),
                        frame_hash(methylation), directions])


def measure(folder, policy, pin, current, trusted_context, packet, metadata, rna, methylation, directions):
    scope = binding(policy, pin, current)
    if ev.identity(scope) != trusted_context or inputs(packet, metadata, rna, methylation, directions) != scope["inputs"]:
        raise ValueError("Changed current evidence")
    candidates = packet["candidates"]
    if set(directions) != {c["pair_sha256"] for c in candidates}:
        raise ValueError("Incomplete discovery directions")
    oriented = [dict(c, direction=directions[c["pair_sha256"]]) for c in candidates]
    native = ev.seal(folder/"native", scope, dict(packet=packet, directions=directions))
    family = stats.analyze(metadata, rna, methylation, oriented, METHOD["seed"])
    analysis = ev.seal(folder/"analysis", dict(scope, native=native), family)
    return dict(native=native, analysis=analysis)


def classify(folder, policy, pin, current, trusted):
    scope = binding(policy, pin, current)
    native = ev.load(folder/"native", scope, trusted["native"])
    family = ev.load(folder/"analysis", dict(scope, native=trusted["native"]), trusted["analysis"])
    packet = native["packet"]
    ev.validate(packet)
    if set(family) != {c["pair_sha256"] for c in packet["candidates"]}:
        raise ValueError("Incomplete analysis")
    rows = []
    for c in sorted(packet["candidates"], key=lambda c: c["pair_sha256"]):
        k = c["pair_sha256"]
        label, reason = stats.proposal(family[k]["matched"], native["directions"][k])
        rows.append(dict(c, classification=label, reason=reason,
                         interaction=family[k]["interaction"]["annotation"]))
    primary = [r["pair_sha256"] for r in rows if r["classification"] in stats.PRIMARY]
    strict = [r["pair_sha256"] for r in rows if r["classification"] == stats.PRIMARY[0]]
    return dict(review_only=True, scope=scope, evidence=trusted, rows=rows, primary=primary,
                without_caution=strict, route="206" if primary else
                ("NO_PRIMARY" if rows else "NO_CANDIDATES"))


def handoff(review, review_pin, robustness, robustness_pin, *, strict=False):
    """Verify complete 206 keys. Preserve annotations, never infer qualitative labels."""
    if (ev.identity(review) != review_pin or ev.identity(robustness) != robustness_pin
            or not review["review_only"] or robustness["parent"] != review_pin):
        raise ValueError("Incompatible interpretation evidence")
    rows = {r["pair_sha256"]: r for r in review["rows"]}
    if set(robustness["rows"]) != set(review["primary"]):
        raise ValueError("Wrong robustness universe")
    arms = []
    for k in review["primary"]:
        row, measures = rows[k], robustness["rows"][k]
        if any(row[f] != measures[f] for f in
               ("pair_sha256", "candidate_pair", "rna_component", "methylation_component")):
            raise ValueError("Different 206 program")
        if not strict or k in review["without_caution"]:
            arms.append(dict(row, robustness=measures))
    for arm in arms:
        for axis in ("rna_component", "methylation_component"):
            arm["shared_"+axis] = sorted(a["pair_sha256"] for a in arms
                                          if arm[axis] == a[axis] and arm is not a)
    return dict(parent205=review_pin, parent206=robustness_pin, strict=strict, arms=arms,
                route="NEEDS_CLASSIFICATION_RULES" if arms else "EMPTY_TUMOR_UNIVERSE")


def annotate(arms, reviewed, signed, expected, labels, label_pin):
    """400 -> 401 boundary. Input pins must come from independent current-run receipts."""
    import pandas as pd
    from . import consensus
    if (ev.identity(signed) != expected or ev.identity(labels) != label_pin
            or labels["parent"] != expected or signed["route"] != "NEEDS_CLASSIFICATION_RULES"):
        raise ValueError("Incompatible classification")
    index = {r["pair_sha256"]: r for r in signed["arms"]}
    if set(index) != set(labels["rows"]) or set(index) != set(arms.pair_sha256):
        raise ValueError("Incomplete current classification")
    rows = []
    for key, row in index.items():
        label = labels["rows"][key]
        if (set(label) != set(consensus.LABELS) or
                label["source_provenance"] != expected):
            raise ValueError("Unbound interpretation")
        rows.append(dict(label, **{k: row[k] for k in consensus.PAIR_COLUMNS}, pair_sha256=key))
    frame = pd.DataFrame(rows)
    keys = [*consensus.PAIR_COLUMNS, "pair_sha256"]
    if set(map(tuple, frame[keys].values)) != set(map(tuple, arms[keys].values)):
        raise ValueError("Different signed arms")
    return consensus.annotate(arms, frame, reviewed)

