"""Synthetic methods and predecessor evidence. Never consume production outcomes."""
import json
from copy import deepcopy
from hashlib import sha256

import numpy as np
import pandas as pd
import pytest

from test_autonomous import issue, local, project, write_notebook
from pancancer_epigenetics import current_evidence as ev, matched205 as m
from pancancer_epigenetics import independent_review as ir, prefix_review as pr
from pancancer_epigenetics import consensus, run_policy, execution_runner as e


def fixture(names=("left", "right"), stamp="now", kind="strong", counts=(40, 55), projects=5):
    rng = np.random.default_rng(127)
    meta = pd.DataFrame([(str(k), sex) for k in range(projects)
                         for sex, n in zip(m.GROUPS, counts) for _ in range(n)],
                        columns=["project_id", "sex_at_birth"])
    group = np.where(meta.sex_at_birth == "female", 1., -1.)
    x = rng.normal(size=len(meta))
    y = rng.normal(size=len(meta))
    if kind == "interaction":
        y = x*group + .07*y
    elif kind == "complete":
        x += 3*group
        y += 3*group
    elif kind == "partial":
        y = x*.5 + y + group*2
        x += 2*group
    else:
        y = .8*x+.2*y
    r = pd.DataFrame({"shared": x})
    meth = pd.DataFrame({n: y for n in names}, index=meta.index)
    candidates = [dict(candidate_pair="id"+n, pair_sha256=ev.identity(n), rna_component="shared",
                       methylation_component=n) for n in names]
    packet = dict(candidates=candidates, sources={"time": stamp, "exporter": ev.identity(stamp)})
    packet["evidence_sha256"] = sha256(json.dumps(packet, sort_keys=True).encode()).hexdigest()
    args = packet, meta, r, meth, {c["pair_sha256"]: 1 for c in candidates}
    scope = dict.fromkeys(["implementation", "method", "runtime", "raw", "source", "parents"], "a"*64)
    scope.update(run="synthetic"+stamp, attempt="a", inputs=ir.inputs(*args))
    policy = dict(scope={k: scope[k] for k in ir.FIXED}, current_methods=ir.METHOD)
    return (policy, ev.identity(policy), scope), args


def review(folder, **kwargs):
    folder.mkdir()
    auth, data = fixture(**kwargs)
    pins = ir.measure(folder, *auth, ev.identity(ir.binding(*auth)), *data)
    result = ir.classify(folder, *auth, pins)
    assert result == ir.classify(folder, *auth, pins)
    return result


def test_reproduction(tmp_path):
    first = review(tmp_path/"a")
    assert review(tmp_path/"b") == first
    changed = review(tmp_path/"c", stamp="later", names=("right", "left"))
    assert first["rows"] == changed["rows"] and first["evidence"] != changed["evidence"]
    renamed = review(tmp_path/"d", names=("novel",))
    assert [r["classification"] for r in renamed["rows"]] == ["RETAINED"]
    assert review(tmp_path/"e", names=())["route"] == "NO_CANDIDATES"


@pytest.mark.parametrize("key", ["method", "implementation", "raw", "source", "runtime", "parents", "attempt"])
def test_scope(tmp_path, key):
    auth, args = fixture(names=())
    pins = ir.measure(tmp_path, *auth, ev.identity(ir.binding(*auth)), *args)
    with pytest.raises((PermissionError, ValueError)):
        ir.classify(tmp_path, *auth[:2], dict(auth[2], **{key: "b"*64}), pins)


def test_input_substitution(tmp_path):
    auth, args = fixture()
    args[2].iloc[0, 0] += .01
    with pytest.raises(ValueError):
        ir.measure(tmp_path, *auth, ev.identity(ir.binding(*auth)), *args)
    args[0]["sources"]["time"] = "other"
    with pytest.raises(ValueError):
        ev.validate(args[0])


def test_checkpoint(tmp_path):
    base = tmp_path/"packet"
    pin = ev.seal(base, {"run": "new"}, [1.2345678901234567])
    assert ev.load(base, {"run": "new"}, pin) == [1.2345678901234567]
    with pytest.raises(ValueError):
        ev.load(base, {"run": "old"}, pin)
    with pytest.raises(PermissionError):
        ev.load(base, {"run": "new"}, None)
    with pytest.raises(FileExistsError):
        ev.seal(base, {}, {})
    (base/"evidence.json").write_bytes(b"[]")
    with pytest.raises(ValueError):
        ev.load(base, {"run": "new"}, pin)
    partial = tmp_path/"partial"
    partial.mkdir()
    (partial/"evidence.json").write_text("{}")
    with pytest.raises(FileNotFoundError):
        ev.load(partial, {}, pin)


def test_statistics():
    assert m.change(1e-15, .1)["relative_attenuation"] is None
    assert m.change(0., 0.)["relative_attenuation"] is None
    assert not m.change(-.5, .5)["same_direction"]
    assert m.profile(np.array([-.9, .1, .55]), 1)["median_absolute"] == .55
    assert m.profile(np.array([.4, .4, .05, .05, .02]), 1)["required"] == 3
    assert m.profile(np.array([-.2]*4), -1)["passes"]
    assert not m.profile(np.array([-.2]*4), 1)["passes"]


@pytest.mark.parametrize("kind", ["complete", "partial", "interaction"])
def test_effects(kind):
    _, (packet, meta, r, y, _) = fixture(names=("z",), kind=kind, counts=(140, 160), projects=7)
    c, = packet["candidates"]
    item = m.analyze(meta, r, y, [dict(c, direction=1)], 42)[c["pair_sha256"]]
    stats = item["matched"]
    assert len(stats["lopo"]) == len(item["interaction"]["lopo"]) == 7
    assert stats["valid_draws"] == 1000
    if kind == "interaction":
        assert item["interaction"]["annotation"] == "SEX_INTERACTION_SUPPORTED"
        assert item["interaction"]["ci"][0] > 0
    else:
        assert stats["intervals"]["attenuation"][0] > 0
        assert m.proposal(stats, 1)[0] == ("RETAINED" if kind == "partial" else "SEX_SENSITIVE_SECONDARY")


@pytest.mark.parametrize("counts,projects", [((19, 100), 6), ((30, 20), 3)])
def test_small(tmp_path, counts, projects):
    result = review(tmp_path/"review", counts=counts, projects=projects)
    assert result["route"] == "NO_PRIMARY"
    assert all(r["interaction"] == "SEX_INTERACTION_INSUFFICIENT" for r in result["rows"])


def test_unstable():
    stats = dict(baseline=dict(passes=True), adjusted=dict(passes=False, median=.09, consistency=1),
                 intervals=dict(b=[.2, .3], a=[.03, .15], attenuation=[.02, .17]),
                 lopo={"a": dict(baseline=dict(median=.2), adjusted=dict(median=.04))})
    assert m.proposal(stats, 1)[0] == "RETAINED_WITH_CAUTION"
    stats["lopo"]["a"]["adjusted"]["median"] = -.02
    assert m.proposal(stats, 1)[0] == "INDETERMINATE"
    stats["adjusted"]["median"] = -.15
    assert m.proposal(stats, 1)[1] == "reversal"
    stats["baseline"]["passes"] = False
    assert m.proposal(stats, 1)[1] == "matched baseline unsupported"


def test_handoff(tmp_path):
    review205 = review(tmp_path/"review")
    pin = ev.identity(review205)
    keys = [*consensus.PAIR_COLUMNS, "pair_sha256"]
    rows = {r["pair_sha256"]: {k: r[k] for k in keys} for r in review205["rows"]}
    robust = dict(parent=pin, rows=rows)
    signed = ir.handoff(review205, pin, robust, ev.identity(robust))
    assert all(len(a["shared_rna_component"]) == 1 for a in signed["arms"])
    parent = ev.identity(signed)
    labels = dict(parent=parent, rows={k: dict(dict.fromkeys(consensus.LABELS, "fixture"),
                                               source_provenance=parent) for k in rows})
    arms = pd.DataFrame(list(rows.values()))
    label_pin = ev.identity(labels)
    assert len(ir.annotate(arms, arms, signed, parent, labels, label_pin)) == 2
    labels["rows"][next(iter(rows))]["scientific_priority"] = "changed"
    with pytest.raises(ValueError):
        ir.annotate(arms, arms, signed, parent, labels, label_pin)
    rows.popitem()
    with pytest.raises(ValueError):
        ir.handoff(review205, pin, robust, ev.identity(robust))


def test_prior(project, local):
    root, plan = project
    write_notebook(root/"notebooks/phase1_synthetic/102_independent.ipynb", "raise PermissionError('gate')")
    r = issue(project)
    with pytest.raises(PermissionError):
        r.run()
    state = e.calculate_sha256(r.record)
    origin = pr.inspect(r, "102", state)
    assert list(origin["prefix"]) == ["100", "101"]
    preparations = {}
    for n in origin["prefix"]:
        old = r.state["notebooks"][n]["attempts"][0]["accepted"]
        preparations[n] = old, deepcopy(old)
    successor = dict(run="fixture", order=r.order, scope=dict(raw=origin["raw"], policy_parent=origin["predecessor"]), current_methods=ir.METHOD)
    link = {"from": ev.identity(origin), "to": ev.identity(successor), "changes": {}}
    args = origin, successor, link, ev.identity(link), preparations
    assert pr.plan(*args)["fresh_kernel"] == "102"
    preparations["100"][1]["inputs"]["changed"] = True
    with pytest.raises(ValueError):
        pr.plan(*args)
    assert e.calculate_sha256(r.record) == state
    first = r.state["notebooks"]["100"]["attempts"][0]
    (r.directory/first["closure"]).write_bytes(b"{}")
    with pytest.raises(ValueError):
        pr.inspect(r, "102", state)


def test_global_change():
    prior = dict(settings=dict(runtime=dict(approval="old", stage={"rng": 42})))
    current = deepcopy(prior)
    current["settings"]["runtime"]["approval"] = "new"
    with pytest.raises(ValueError):
        pr.compare(prior, current, {})
    pr.compare(prior, current, {"approval": ["old", "new"]})
    current["settings"]["runtime"]["stage"]["rng"] = 0
    with pytest.raises(ValueError):
        pr.compare(prior, current, {"approval": ["old", "new"]})



def test_rejected_evidence_survives(project, monkeypatch):
    from test_autonomous import PACKET
    root, plan = project
    plan["sequence"].append(205)
    plan["notebooks"]["205"] = {}
    write_notebook(root/"notebooks/phase1_synthetic/205_fixture.ipynb", "pass")
    r = issue(project)
    row = r.state["notebooks"]["205"]
    attempt = r.start_attempt("205", row, {"settings": r.settings("205")})
    attempt["policy"] = r.policy_pin
    row["state"] = "RUNNING"
    r.save()
    monkeypatch.setenv(run_policy.PIN, r.policy_pin)
    packet = dict(candidates=PACKET["candidates"], sources={"time": "changed"})
    packet["evidence_sha256"] = sha256(json.dumps(packet, sort_keys=True).encode()).hexdigest()
    with pytest.raises(PermissionError, match="new owner disposition"):
        run_policy.decision205(r.directory, root, "205", attempt["id"], packet)
    folder = r.directory/attempt["id"]
    assert e.read_json(folder/"matched205/evidence.json") == packet
    assert not (folder/"decision205.json").exists() and not (folder/"closure.json").exists()


def test_no_activation(project):
    root, plan = project
    plan["sequence"].append(205)
    plan["notebooks"]["205"] = {}
    write_notebook(root/"notebooks/phase1_synthetic/205_fixture.ipynb", "pass")
    plan["runtime_approval_sha256"] = "a"*64
    with pytest.raises(PermissionError, match="ratified"):
        issue(project)
    assert not (root/"runs/fixture").exists()


def test_multiplicity():
    family = {"a": {"interaction": {"p": .01}}, "b": {"interaction": {"p": .02}},
              "c": {"interaction": {"annotation": "SEX_INTERACTION_INSUFFICIENT"}}}
    m.by(family)
    assert family["a"]["interaction"]["by"] == pytest.approx(.055)
    assert family["a"]["interaction"]["annotation"] == "SEX_INTERACTION_NOT_DETECTED"


def test_observations():
    _, (packet, meta, rna, meth, _) = fixture()
    pairs = pd.DataFrame(packet["candidates"])
    ns = dict(methylation_chromosome_names=["chrX", "chrY"],
              methylation_hm450_ica_component_names=list(meth),
              selected_probe_chromosome_fractions={"chrX": .2, "chrY": .1},
              methylation_ica_chromosome_power_fraction=np.array([[.4, .1], [.5, .1]]),
              candidate_methylation_components=list(meth), sex_sensitivity_metadata=meta,
              rna_candidate_scores_sex=rna, methylation_candidate_scores_sex=meth,
              cross_omic_candidate_pairs=pairs, cross_omic_candidate_project_correlations=pairs)
    tables = ev.observations(ns)
    assert len(tables["effects"]) == 15
    assert tables["chromosomes"]["left"]["chrX"]["enrichment"] == 2
    assert ev.identity(tables)
