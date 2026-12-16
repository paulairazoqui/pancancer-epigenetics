"""Opt-in read-only check of the pre-amendment supervised sampling prefix."""

import json
import os
from decimal import Decimal, localcontext
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from pancancer_epigenetics import phase7_connectivity as mc
from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics.utils.file_checks import calculate_sha256


@pytest.mark.skipif("PHASE7_REFERENCE_ROOT" not in os.environ, reason="external prefix")
def test_definitive_01_prefix(monkeypatch):
    root = Path(os.environ["PHASE7_REFERENCE_ROOT"])
    run = root / "data/interim/definitive_runs/definitive-01"
    state = json.loads((run / "state.json").read_bytes())
    attempt = run / state["notebooks"]["701"]["attempts"][-1]["id"]
    cal = json.loads((attempt / "calibration.json").read_bytes())
    obs = json.loads((attempt / "observed.json").read_bytes())
    assert cal["attempt"] == obs["attempt"] == attempt.name
    assert state["approvals"]["701:observed"]["evidence"] == cal
    assert state["approvals"]["701:randomization"]["evidence"] == obs
    envelope = root / next(k for k in cal["files"] if k.endswith("/envelope.json"))
    assert calculate_sha256(envelope) == cal["native"]["envelope_sha256"]
    env = json.loads(envelope.read_bytes())
    directory = envelope.parents[2]
    assert env["execution_identity"] == directory.name
    registered = state["notebooks"]["700"]["result"]["registered"][
        "phase7.700.analysis_metadata"
    ]
    assert calculate_sha256(root / registered["path"]) == registered["sha256"]
    authority = json.loads((root / registered["path"]).read_bytes())
    assert env["authority"] == authority["execution_fingerprint"]
    spec = authority["execution_specification"]
    family = spec["primary_family"]
    programs = [item["program_id"] for item in spec["programs"]]
    perts = family["perturbagen_ids"]
    keys = downstream.family_from_axes(programs, perts, family)
    checkpoint_id = mc.identity(
        "primary-checkpoint", [directory.name, obs["native"]["observed_sha256"]]
    )
    path = directory / "primary.npz"
    before = calculate_sha256(path)
    boundary, native = mc.read_state(path, checkpoint_id, {"active", "stop", "g", "L"})
    # No observed matrix is re-scored. Infer sampled membership from the native prefix.
    eligible = native["active"] | (native["stop"] != 0)
    assert eligible.shape == (len(perts), len(programs))
    assert eligible.size == len(keys)
    h, bmax = env["h"], env["bmax"]
    assert h == spec["sequential_monte_carlo"]["exceedance_target_h"]
    assert bmax == spec["multiplicity"]["final_bmax"]
    scorer = Mock(side_effect=AssertionError("additional scoring"))
    monkeypatch.setattr(mc, "write_state", Mock(side_effect=AssertionError("write")))
    end, arrays = mc.run_primary(
        scorer,
        None,
        eligible,
        path=path,
        checkpoint_id=checkpoint_id,
        h=h,
        bmax=bmax,
        interval=1000,
        batch_size=1,
        decision_policy=mc.BY_DECISION_CERTIFIED_V1,
    )
    scorer.assert_not_called()
    assert calculate_sha256(path) == before
    assert boundary == end == 843000
    for name in arrays:
        np.testing.assert_array_equal(native[name], arrays[name])
    decision = mc.primary_certificate(end, arrays, eligible, h, bmax)
    assert decision["decision_complete"] and decision["unfinished"] == 1484
    assert decision["possible"] == decision["guaranteed"] == 2395
    assert decision["unresolved"] == 0
    assert decision["possible_mask"] == decision["guaranteed_mask"]
    # Independently step up in Decimal directly from native counts and times.
    with localcontext() as ctx:
        ctx.prec = 60
        m = len(keys)
        harmonic = sum(Decimal(1) / i for i in range(1, m + 1))
        for endpoint in ("possible", "guaranteed"):
            values = []
            for g, length, code, active in zip(
                *(arrays[k].T.flat for k in ("g", "L", "stop", "active"))
            ):
                if active and endpoint == "guaranteed":
                    value = min(Decimal(1), Decimal(h) / (int(length) + 1))
                elif active or code == 2:
                    value = Decimal(int(g) + 1) / (bmax + 1)
                elif code == 1:
                    value = Decimal(h) / int(length)
                else:
                    value = Decimal(1)
                values.append(value)
            cutoff = max(
                (
                    p
                    for rank, p in enumerate(sorted(values), 1)
                    if p * m * harmonic <= rank * Decimal("0.05")
                ),
                default=0,
            )
            mask = np.array([p <= cutoff for p in values])
            assert mc.array_identity(mask) == decision[endpoint + "_mask"]
    print(before, decision)
