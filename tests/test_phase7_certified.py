"""Reference equivalence, restart semantics and persisted decision evidence."""

import itertools
import json
from copy import deepcopy
from fractions import Fraction
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

from pancancer_epigenetics import phase7_connectivity as mc
from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics import phase7_execution as upstream
from test_notebook_701_execution import run_cell


def test_exhaustive_continuations():
    for cap in range(1, 9):
        for h in range(1, cap + 2):
            for stream in itertools.product((0, 1), repeat=cap):
                hits = np.flatnonzero(stream) + 1
                hit = len(hits) >= h
                end = hits[h - 1] if hit else cap
                terminal = (
                    Fraction(h, int(end)) if hit else Fraction(sum(stream) + 1, cap + 1)
                )
                for length in range(end + 1):
                    stop = 0 if length < end else (1 if hit else 2)
                    args = [
                        np.array([x])
                        for x in (sum(stream[:length]), length, stop, not stop)
                    ]
                    lo, hi = mc.terminal_bounds(*args, h, cap)
                    assert lo[0] <= float(terminal) <= hi[0]
                    if stop:
                        assert lo[0] == hi[0] == float(terminal)


def test_complete_by_masks_ties_and_inclusive_boundary():
    for p in itertools.product((0.001, 0.01, 0.04, 1.0), repeat=4):
        passing = [
            i for i, x in enumerate(sorted(p), 1) if x * 4 * (25 / 12) <= i * 0.05
        ]
        cutoff = sorted(p)[max(passing) - 1] if passing else 0
        np.testing.assert_array_equal(mc.adjust_by(p) <= 0.05, np.array(p) <= cutoff)
    for x, expected in [(0.05, True), (np.nextafter(0.05, 1), False)]:
        assert (mc.adjust_by([x])[0] <= 0.05) == expected
    tie = 0.05 / 1.5
    assert (mc.adjust_by([tie, tie]) <= 0.05).all()
    # An unfinished upper endpoint exactly on the cutoff must defer to the guard.
    arrays = dict(
        g=np.array([0], np.int32),
        L=np.array([19], np.int32),
        active=np.array([True]),
        stop=np.array([0], np.int8),
    )
    deferred = mc.primary_certificate(19, arrays, arrays["active"], 1, 99)
    assert deferred["nominal_masks_agree"] and deferred["unresolved"] == 0
    assert deferred["possible_mask"] == deferred["guaranteed_mask"]
    assert not deferred["decision_complete"]
    arrays["L"][0] = 20
    assert mc.primary_certificate(20, arrays, arrays["active"], 1, 99)[
        "decision_complete"
    ]


def test_all_two_row_terminal_completions():
    # For h=1 all continuations reduce to first-hit times, or cap + 1 for no hit.
    cap = 80
    for boundary in (10, 30, 31, 60, 61, 79):
        for first in (0, 1, boundary):
            lengths = np.array([first or boundary, boundary], np.int32)
            stop = np.array([int(first > 0), 0], np.int8)
            arrays = dict(
                g=stop.astype(np.int32), L=lengths, stop=stop, active=stop == 0
            )
            decision = mc.primary_certificate(
                boundary, arrays, np.ones(2, bool), 1, cap
            )
            remaining = range(boundary + 1, cap + 2)
            masks = set()
            for a, b in itertools.product([first] if first else remaining, remaining):
                # Exact BY for two hypotheses passes rank 2 at 1/30 and rank 1 at 1/60.
                both = min(a, b) >= 30
                masks.add((both or a >= 60, both or b >= 60))
            if decision["decision_complete"]:
                assert len(masks) == 1
                assert decision["guaranteed_mask"] == mc.array_identity(
                    np.array(masks.pop())
                )
            if len(masks) > 1:
                assert not decision["nominal_masks_agree"]
                assert decision["unresolved"] > 0


def test_interrupted_certification_and_reference(tmp_path):
    observed = np.ones((2, 2))
    eligible = np.array([[True, True], [True, False]])
    options = dict(h=1, bmax=1000, batch_size=17, interval=50, checkpoint_id="fixed")

    def scores(ids, active):
        return np.tile([[0.0, -1.0], [0.0, 1.0]], (len(ids), 1, 1))

    def run(name, scorer=scores, **kwargs):
        return mc.run_primary(
            scorer, observed, eligible, path=tmp_path / name, **options, **kwargs
        )

    policy = dict(decision_policy=mc.BY_DECISION_CERTIFIED_V1)
    reference, terminal = run("reference")
    assert reference == 1000 and not terminal["active"].any()
    assert run("restart", interrupt_after=50, **policy)[0] == 50
    full, state = run("full", **policy)
    end, resumed = run("restart", **policy)
    assert full == end == 100
    assert state["active"].sum() == 2 and not state["stop"][state["active"]].any()
    assert run("prefix", interrupt_after=end)[0] == end
    original = (tmp_path / "prefix").read_bytes()
    scorer = Mock(side_effect=AssertionError("unexpected scoring"))
    _, loaded = run("prefix", scorer, **policy)
    scorer.assert_not_called()
    assert original == (tmp_path / "prefix").read_bytes()
    for k in state:
        np.testing.assert_array_equal(state[k], resumed[k])
        np.testing.assert_array_equal(state[k], loaded[k])
    for result in (state, terminal):
        lo, hi = mc.terminal_bounds(
            result["g"], result["L"], result["stop"], result["active"], 1, 1000
        )
        for endpoint in (lo, hi):
            np.testing.assert_array_equal(
                mc.adjust_by(endpoint) <= 0.05, [True, True, False, False]
            )
    with pytest.raises(ValueError, match="Unknown"):
        run("prefix", scorer, decision_policy="other")
    with pytest.raises(ValueError, match="Incompatible"):
        mc.read_state(tmp_path / "prefix", "foreign", set(state))
    with np.load(tmp_path / "prefix") as source:
        changed = dict(source)
    changed["g"][0, 0] += 1
    np.savez(tmp_path / "bad.npz", **changed)
    with pytest.raises(ValueError, match="Corrupted"):
        run("bad.npz", scorer, **policy)


@pytest.mark.parametrize("shape", [(1, 1), (3, 2), (2, 5)])
def test_policy_scoped_restart_and_dimensions(tmp_path, monkeypatch, shape):
    amendment = tmp_path / mc.DECISION_AMENDMENT
    amendment.parent.mkdir(parents=True)
    amendment.write_text("synthetic")
    obs = np.ones(shape)
    eligible = np.ones(shape, dtype=bool)
    assert mc.PRIMARY_POLICY == mc.BY_DECISION_CERTIFIED_V1
    certified = mc.decision_policy(tmp_path)
    assert certified["name"] == mc.BY_DECISION_CERTIFIED_V1
    monkeypatch.setattr(mc, "PRIMARY_POLICY", mc.REFERENCE_FULL_SAMPLING)
    reference = mc.decision_policy(tmp_path)
    assert reference["name"] == mc.REFERENCE_FULL_SAMPLING
    assert mc.identity("execution", [shape, certified]) != mc.identity(
        "execution", [shape, reference]
    )
    assert mc.COMPETITIVE_DRAWS == 10_000

    def run(path, **kwargs):
        policy = mc.decision_policy(tmp_path)
        execution = mc.identity("execution", [shape, policy])
        return mc.run_primary(
            lambda ids, active: np.zeros((len(ids), *shape)),
            obs,
            eligible,
            h=1,
            bmax=200,
            interval=80,
            batch_size=13,
            path=tmp_path / path,
            checkpoint_id=mc.identity("primary-checkpoint", [execution, "observed"]),
            decision_policy=policy["name"],
            **kwargs,
        )

    end, full = run("reference")
    assert end == 200 and not full["active"].any()
    monkeypatch.setattr(mc, "PRIMARY_POLICY", mc.BY_DECISION_CERTIFIED_V1)
    with pytest.raises(ValueError, match="Incompatible"):
        run("reference")
    # A validated resume boundary must be checked before scoring.
    assert run("restart", interrupt_after=70)[0] == 70
    end, restarted = run("restart")
    assert end == 70 and run("direct")[0] == 80
    assert restarted["active"].all()
    assert mc.primary_certificate(end, restarted, eligible, 1, 200)["decision_complete"]
    monkeypatch.setattr(mc, "PRIMARY_POLICY", "unknown")
    with pytest.raises(ValueError, match="Unknown"):
        run("invalid")


def test_persisted_unfinished_zero_discoveries(tmp_path):
    # A real rank-one budget and an ordinary checkpoint with one exceedance
    # on each unfinished row, sufficient here to rule out every rejection
    # when only one row remains active.
    programs, perts = ["Z", "A"], [f"P{i:03}" for i in range(50)]
    budget = upstream.by_rank1_budget(len(programs) * len(perts))
    cap, h = budget["final_bmax"], upstream.SEQUENTIAL_EXCEEDANCE_TARGET
    keys = pd.MultiIndex.from_product([programs, perts], names=downstream.KEYS)
    table = keys.to_frame(index=False)
    table["n_evaluable_cell_lines"] = table["n_evaluable_lineages"] = 5
    table["C_raw"] = 1.0
    table.loc[[0, 51], "C_raw"] = -1.0
    table.loc[1, "n_evaluable_cell_lines"] = 0
    table["evaluability_status"] = np.where(
        table.index == 1, "NOT_EVALUABLE", "EVALUABLE"
    )
    table["directional_status"] = mc.descriptive_sign(table.C_raw)
    table["T_observed"] = table.C_raw.abs()
    env = dict(
        PROGRAM_IDS=programs,
        perturbagen_ids=perts,
        family_index=keys,
        primary_family=table,
        PRIMARY_BY_Q=0.05,
        FINAL_BMAX=cap,
        MC_EXCEEDANCE_TARGET=h,
    )
    run_cell(env, 2)
    run_cell(env, 25)
    run_cell(env, 26)
    eligible = env["family_to_matrix"](table.evaluability_status.eq("EVALUABLE"))
    arrays = {
        k: np.zeros(eligible.shape, dtype=t)
        for k, t in zip(
            ("g", "L", "stop", "active"), (np.int32, np.int32, np.int8, bool)
        )
    }
    for key, values in dict(
        g=[1, h], L=[1000, h], stop=[0, 1], active=[True, False]
    ).items():
        arrays[key][eligible] = values[1]
        arrays[key][0, 0] = values[0]
    env.update(
        EXECUTION_SPEC_PAYLOAD={
            "decision_policy": {"name": mc.BY_DECISION_CERTIFIED_V1}
        },
        EXECUTION_SPEC_HASH="exec",
        primary_state=arrays,
        active_primary_mask_2d=eligible,
        next_replicate_id=1000,
    )
    for i in range(37, 41):
        run_cell(env, i)
    decision = env["primary_decision"]
    assert decision["decision_complete"] and decision["possible"] == 0
    assert not decision["sampling_complete"]
    output = env["primary_perturbagen_connectivity"]
    persisted, _ = mc.stage_table("primary", output, tmp_path / "primary.csv", {})
    assert persisted.p_conditional.isna().sum() == 2
    assert persisted.mc_stop_reason[:2].tolist() == [
        "BY_DECISION_CERTIFIED",
        "NOT_SAMPLED",
    ]
    assert persisted.loc[0, "p_lower"] == 2 / (cap + 1)
    assert persisted.loc[0, "p_upper"] == h / 1001
    assert persisted.loc[51, "p_conditional"] == 1
    stopping = dict(exceedance_target_h=h, final_bmax=cap)
    evidence = dict(
        **stopping,
        committed_boundary=1000,
        decision=decision,
        checkpoint_identity=mc.identity("primary-checkpoint", ["exec", "obs"]),
        native_stop_counts={"0": 2, "1": 98, "2": 0},
        arrays={k: mc.array_identity(v) for k, v in arrays.items()},
    )
    metadata = dict(
        primary_randomization=evidence,
        execution_identity="exec",
        observed_identity="obs",
        execution=dict(
            stopping=stopping,
            engineering=dict(checkpoint_interval_replicates=1000),
            decision_policy=dict(name=mc.BY_DECISION_CERTIFIED_V1, q=0.05),
        ),
        evaluability=dict(minimum_cell_lines=4, minimum_lineages=3),
        multiplicity=dict(
            **budget,
            adjusted_values="conservative upper endpoints, _lower gives lower bounds",
        ),
    )
    restored = json.loads(json.dumps(metadata))
    downstream.validate_primary_evidence(persisted, restored, programs, perts)
    invalid = deepcopy(restored)
    invalid["execution"]["decision_policy"]["name"] = mc.REFERENCE_FULL_SAMPLING
    invalid["primary_randomization"]["decision"]["policy"] = mc.REFERENCE_FULL_SAMPLING
    with pytest.raises(ValueError, match="Primary certificate"):
        downstream.validate_primary_evidence(persisted, invalid, programs, perts)
    invalid = deepcopy(restored)
    invalid["primary_randomization"]["decision"]["nominal_masks_agree"] = False
    with pytest.raises(ValueError, match="Primary certificate"):
        downstream.validate_primary_evidence(persisted, invalid, programs, perts)
    for key, value in [
        ("p_upper", 1),
        ("mc_g", 2),
        ("mc_stop_reason", "NOT_SAMPLED"),
        ("q_BY_global_lower", 0),
        ("Bmax", cap + 1),
        ("p_conditional", 0.1),
        ("primary_support_status", "PRIMARY_BY_SUPPORTED"),
    ]:
        invalid = persisted.copy()
        invalid.loc[0, key] = value
        with pytest.raises((AssertionError, ValueError)):
            downstream.validate_primary_evidence(invalid, restored, programs, perts)
    for key in ("checkpoint_identity", "arrays", "decision", "native_stop_counts"):
        invalid = deepcopy(restored)
        invalid["primary_randomization"][key] = {}
        with pytest.raises(ValueError):
            downstream.validate_primary_evidence(persisted, invalid, programs, perts)
