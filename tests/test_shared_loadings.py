"""Bounded 400/401 scientific and publication tests. No production data."""

from contextlib import ExitStack
import json

import h5py
import numpy as np
import pandas as pd
import pytest
from scipy.stats import rankdata

from pancancer_epigenetics import consensus as cs, correspondence as c
from pancancer_epigenetics import execution_runner as runner, phase4_handoff as h
from pancancer_epigenetics.utils import paths as path_module
from pancancer_epigenetics.utils.paths import Paths


def inputs(k=2, n=32):
    rng = np.random.default_rng(71)
    axes = [f"RNA_IC{81-i:03}" for i in range(max(1, k))]
    programs = [f"ICA_PROGRAM_{61+i}" for i in range(k)]
    names = [f"G{i:03}" for i in range(n)]
    values = rng.normal(size=(n, len(axes)))
    tumor = pd.DataFrame(values, columns=axes)
    tumor["gene_name"] = names
    tumor["gene_id"] = ["id" + x for x in names]
    tumor["filtered_matrix_row_index"] = np.arange(n)
    cell = pd.DataFrame(-values[:, :k], columns=programs)
    cell["gene"] = [x + " (10)" for x in names]
    arms = pd.DataFrame(
        {
            "candidate_pair": [f"arm{i}" for i in range(len(axes) + 1)],
            "rna_component": [*axes, axes[0]],
            "methylation_component": ["METH_IC001"] * len(axes) + ["METH_IC002"],
            "pair_sha256": [f"{i:064x}" for i in range(len(axes) + 1)],
        }
    )
    robust = pd.DataFrame({"program_id": programs})
    for key in cs.FLAGS:
        robust[key] = "context" if key in cs.FLAGS[:2] else True
    return arms, robust, tumor, cell


def test_reference_is_common_restarted_and_uses_destination_symbol_ties():
    assert (c.SEED, c.DRAWS) == (20260818, 10000)
    arms, robust, tumor, cell = inputs(2, 21)
    tumor.iloc[:5, 0] = [9, -9, 9, 9, -9]
    cell.iloc[:5, 0] = [-9, 9, -9, -9, 9]
    axes, programs = sorted(set(arms.rna_component)), list(robust.program_id)
    mapping, x, y = c.align(tumor, cell, axes, programs)
    shuffled = c.align(
        tumor.iloc[::-1], cell.sample(frac=1, random_state=4), axes, programs
    )
    for a, b in zip((mapping, x, y), shuffled):
        pd.testing.assert_frame_equal(a, b)
    pairs, _ = c.compare(x, y, draws=37)
    assert len(pairs) == 4
    assert c.extremes(y.to_numpy()[::-1], y.index[::-1], 3)[:, 0].tolist() == [
        20,
        19,
        18,
    ]

    def norm(v):
        centered = v - v.mean(axis=0)
        return centered / np.sqrt((centered**2).sum(axis=0))

    def tail(v, k):
        out = np.zeros(v.shape)
        for j in range(v.shape[1]):
            chosen = sorted(range(len(v)), key=lambda i: (-abs(v[i, j]), x.index[i]))[
                :k
            ]
            out[chosen, j] = np.sign(v[chosen, j])
        return out

    a, b = x.to_numpy(), y.to_numpy()
    u, v = norm(a), norm(b)
    ar, br = norm(rankdata(a, axis=0)), norm(rankdata(b, axis=0))

    def stats(order):
        r = u.T @ v[order]
        s = np.sign(r)
        return np.array(
            [abs(r), s * (ar.T @ br[order]), s * (tail(a, 3).T @ tail(b[order], 3)) / 3]
        )

    observed = stats(np.arange(len(x)))
    rng = np.random.default_rng(20260818)
    counts = sum(stats(rng.permutation(len(x))) >= observed for _ in range(37))
    for route, expected in zip(c.ROUTES, counts):
        np.testing.assert_array_equal(pairs[route + "exceedances"], expected.ravel())
        np.testing.assert_allclose(
            pairs[route + "empirical_p_value"], (1 + expected.ravel()) / 38
        )
    assert pairs.signed_top_loading_score_05.max() == 1


def test_reciprocal_and_unresolved():
    values = pd.DataFrame(0.0, index=range(8), columns=c.METRICS)
    values["abs_pearson_r"] = [0.9, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3]
    for prefix in c.ROUTES:
        values[prefix + "exceedances"] = [0, 0, 0, 0, 0, 99, 99, 99]
    values["oriented_spearman_r"] = 0.5
    pairs, summary = c.classify(values, list("ABCD"), ["X", "Y"], 99)
    assert pairs.mutual_nearest_neighbor.tolist() == [True, True] + [False] * 6
    assert summary.correspondence_class.tolist() == [
        "UNCLASSIFIED",
        "AMBIGUOUS_CORRESPONDENCE",
        "PARTIAL_CORRESPONDENCE",
        "NOT_RECOVERABLE",
    ]
    assert summary.cell_line_program.isna().all()
    values.loc[0, "oriented_spearman_r"] = -0.5
    _, summary = c.classify(values, list("ABCD"), ["X", "Y"], 99)
    assert summary.iloc[0].cell_line_program == "Y"
    assert summary.iloc[0].correspondence_class == c.FULL


def test_empty_tumor_and_bad_symbols(monkeypatch):
    arms, robust, tumor, cell = inputs()
    monkeypatch.setattr(c.np.random, "default_rng", lambda *_: pytest.fail("sampling"))
    bundle, _, _ = h.comparison(arms.iloc[:0], robust, tumor, cell)
    assert bundle[1].empty and bundle[-1]["permutation_count"] == 0
    assert bundle[-1]["empty_sides"] == ["tumor"]
    for bad in [
        cell.assign(gene="G001 (2)"),
        cell.assign(ICA_PROGRAM_61=1),
        cell.assign(ICA_PROGRAM_61=np.inf),
    ]:
        with pytest.raises(ValueError):
            h.comparison(arms, robust, tumor, bad)


@pytest.fixture
def disposable(tmp_path, monkeypatch):
    root = Paths.root
    registry = json.loads(Paths.artifact_registry.read_bytes())
    monkeypatch.setattr(path_module, "PROJECT_ROOT", tmp_path)
    for attr in ("root", "artifact_registry", "consensus_programs"):
        monkeypatch.setattr(
            Paths, attr, tmp_path / getattr(Paths, attr).relative_to(root)
        )
    monkeypatch.setenv("PANCANCER_REBUILD_PHASE4", "1")
    Paths.artifact_registry.parent.mkdir()
    Paths.artifact_registry.write_text(json.dumps(registry))
    return tmp_path


def test_annotation_applicability():
    arms = inputs()[0]
    labels = arms[h.PAIR].copy()
    for col in cs.LABELS:
        labels[col] = "fixture"
    for stale in (
        arms.iloc[:-1],
        pd.concat([arms, arms]),
        arms.assign(pair_sha256="f" * 64),
        arms.assign(rna_component="reassigned"),
        arms.assign(pair_sha256=arms.pair_sha256[::-1].tolist()),
    ):
        with pytest.raises((ValueError, AssertionError)):
            cs.annotate(arms, labels, stale)
    with pytest.raises(ValueError):
        cs.annotate(arms, labels.assign(scientific_priority=""), arms)


@pytest.mark.parametrize("k,n", [(0, 18), (1, 29), (2, 33), (3, 47),(0,19)])
def test_release_chain(disposable, monkeypatch, k, n):
    arms, robust, tumor, cell = inputs(k, n)
    if n==19:
        arms=arms.iloc[:0].copy()
    tumor["gene_id"] = [f"ENSG{i:011d}.1" for i in range(n)]
    rng = np.random.default_rng(102)
    draws = 199
    bundle, x, y = h.comparison(arms, robust, tumor, cell, draws=draws)
    assert len(bundle[1]) == k * max(k, 1)
    assert bundle[-1]["supported"] == k
    registry = json.loads(Paths.artifact_registry.read_bytes())["artifacts"]
    parents = h.identities(
        {
            key: record
            for key, record in registry.items()
            if key.split(".")[1]
            in {"205", "206", "302", "303", "306", "307", "308", "309", "310", "311"}
        }
    )
    assert h.publish(400, bundle, parents) == 5
    release, records = h.read_release(400, parents)
    with pytest.raises(ValueError):
        h.read_release(400, {})
    h.comparison(arms, robust, tumor, cell, previous=release, draws=draws)
    profile = fixture_profile(arms.to_dict("records"),"signed")
    arms.attrs.update(profile=profile,decision_parent="signed")
    with pytest.raises(ValueError):
        h.tumor_profile.labels(profile,arms,"stale")
    # Exercise the notebook handoff with a bounded reference, including HDF5 row restoration.
    compare = h.comparison
    monkeypatch.setattr(
        h, "comparison", lambda *a, **kw: compare(*a, **kw, draws=draws)
    )
    expr = rng.normal(size=(9, n))
    cell_expr = rng.normal(size=(6, n)) * 3 + 2
    h5 = disposable / "test.h5"
    with h5py.File(h5, "w") as store:
        store["logcpm"] = expr.T
    rna = pd.DataFrame(
        {key: [f"sample{i}" for i in range(9)] for key in h.p2.SAMPLE_COLUMNS}
    )
    for axis in x:
        rna[axis] = rng.normal(size=9)
    expression = pd.DataFrame(cell_expr, columns=cell.gene)
    expression["ModelID"] = list("abcdef")
    scores = expression[["ModelID"]].copy()
    for program in y:
        scores[program] = rng.normal(size=6)
    with ExitStack() as stack:
        results, dependencies = h.build_consensus(
            stack, parents, arms, robust, tumor, cell, rna, h5, scores, expression
        )
    assert h.publish(401, results, dependencies) == 6
    (catalog, weights, ts, cscores, context, meta), _ = h.read_release(
        401, dependencies
    )
    assert len(catalog) == k and len(weights) == n * k
    assert len(context) == (k + 1 if k else 0)
    assert meta["family_count"] == int(bool(k))
    assert meta["methylation_count"] == (2 if k else 0)
    assert catalog.tumor_rna_axis.tolist() == sorted(x)[:k]
    assert ts.shape == (9, 5 + k) and cscores.shape == (6, 1 + k)
    assert cscores.ModelID.tolist() == list("abcdef")
    assert catalog.consensus_program_id.tolist() == [
        f"CONSENSUS_TX_{i+1:02}" for i in range(k)
    ]
    assert len(pd.read_csv(disposable / h.FIDELITY)) == k
    if not k:
        assert meta["reference_moments"] == {}
    for i, event in enumerate(catalog.itertuples()):
        name = event.consensus_program_id
        assert event.orientation_multiplier == -1
        u = x[event.tumor_rna_axis].to_numpy()
        expected = (u - u.mean()) / np.sqrt(sum((u - u.mean()) ** 2))
        np.testing.assert_allclose(
            weights.loc[weights.consensus_program_id == name, "consensus_weight"],
            expected,
        )
        for side, data, frame in (
            ("tumor", expr, ts),
            ("cell_line", cell_expr, cscores),
        ):
            raw = (
                pd.DataFrame(data)
                .apply(lambda v: (v - v.mean()) / v.std())
                .dot(expected)
            )
            np.testing.assert_allclose(frame[name], (raw - raw.mean()) / raw.std())
            params = meta["reference_moments"][side]
            np.testing.assert_allclose(params["genes"]["mean"], data.mean(axis=0))
            assert params["programs"]["sd"][i] == pytest.approx(raw.std())
        assert event.cell_line_native_score_pearson == pytest.approx(
            -scores[event.cell_line_program].corr(cscores[name])
        )
    from pancancer_epigenetics.analysis_parameters import (
        load_consensus_programs,
        align_program_columns,
    )

    ids = [obj.program_id for obj in load_consensus_programs()]
    assert ids == meta["catalog_order"]
    from pancancer_epigenetics.notebook_800_inputs import phase4_reference

    def external_reference():
        return phase4_reference(disposable, json.loads(Paths.artifact_registry.read_bytes()),
                                Paths.artifact_registry)

    if k:
        matrix, symbols, _, _ = external_reference()
        assert list(matrix) == ids and symbols == meta["gene_axis"]
        assert matrix.shape == (n, k)
        np.testing.assert_allclose(matrix.to_numpy().T.ravel(), weights.consensus_weight)
    else:
        with pytest.raises(ValueError, match="nonexecution"):
            external_reference()
    pd.testing.assert_frame_equal(
        align_program_columns(cscores, ids, metadata_columns=["ModelID"]), cscores
    )
    (disposable / h.FIDELITY).write_bytes(b"changed")
    with pytest.raises((ValueError, AssertionError, KeyError)):
        h.read_release(401, dependencies)


def test_projection_against_hand_average_and_source_flip():
    arms, robust, tumor, cell = inputs(1, 5)
    axis, prog = arms.rna_component[0], robust.program_id[0]
    tumor[axis] = [0.0, 1.0, 2.0, 3.0, 4.0]
    cell[prog] = [2.0, 1.0, 0.0, -2.0, -1.0]
    mapping, u, v = c.align(tumor, cell, [axis], [prog])
    annotated = cs.annotate(
        arms, arms[h.PAIR].assign(**{f: "fixture" for f in cs.LABELS}), arms
    )
    rng = np.random.default_rng(37)
    data = pd.DataFrame(rng.normal(size=(7, 5)), columns=mapping.gene_symbol)
    systems = {}
    for side, key, name in (
        ("tumor", "case_submitter_id", axis),
        ("cell_line", "ModelID", prog),
    ):
        meta = pd.DataFrame({key: list("abcdefg")})
        systems[side] = meta, meta.assign(**{name: range(7)}), data.set_axis(meta[key])

    def build(sign):
        summary = pd.DataFrame(
            [
                {
                    c.AXIS: axis,
                    c.CELL: prog,
                    c.SIGN: sign,
                    "correspondence_class": c.FULL,
                    "tumor_arm_count": 2,
                    "pearson_r": 0.9 * sign,
                    "abs_pearson_r": 0.9,
                    "empirical_q_value": 0.01,
                }
            ]
        )
        return cs.construct(
            summary, annotated, mapping, u, v, tumor, cell, systems, robust
        )

    original = build(-1)
    np.testing.assert_allclose(
        original[1].consensus_weight, np.array([-4, -2, 0, 3, 3]) / np.sqrt(38)
    )
    with pytest.raises(ValueError, match="orientation"):
        build(1)
    cell[prog] *= -1
    v = -v
    systems["cell_line"][1][prog] *= -1
    flipped = build(1)
    np.testing.assert_allclose(
        flipped[1].consensus_weight, original[1].consensus_weight
    )
    np.testing.assert_allclose(flipped[0][cs.FIDELITY], original[0][cs.FIDELITY])
    systems["cell_line"][2].columns = mapping.gene_symbol[::-1]
    with pytest.raises(ValueError, match="order"):
        build(1)
    with pytest.raises(ValueError, match="Degenerate"):
        cs.project(np.ones((4, 2)), np.ones((2, 1)))


def test_tested_without_support_and_inclusive_enumeration(monkeypatch):
    from itertools import permutations
    from scipy.stats import false_discovery_control

    arms, robust, tumor, cell = inputs(2, 4)
    tumor.iloc[:, :2] = np.array([[-1, 1], [-1, -1], [1, 1], [1, -1]])
    cell.iloc[:, :2] = np.array([[-1, 1], [1, 1], [1, -1], [-1, -1]])
    orders = list(permutations(range(4)))

    class Enumerate:
        def __init__(self, seed):
            assert seed == 20260818
            self.orders = iter(orders)

        def permutation(self, n):
            assert n == 4
            return list(next(self.orders))

    monkeypatch.setattr(c.np.random, "default_rng", Enumerate)
    bundle, x, y = h.comparison(arms, robust, tumor, cell, draws=24)
    pairs = bundle[1]
    assert len(pairs) == 4 and bundle[-1]["state"] == "tested_none_supported"
    for route in c.ROUTES:
        assert pairs[route + "exceedances"].ge(1).all()
        np.testing.assert_allclose(
            pairs[route + "empirical_q_value"],
            false_discovery_control(pairs[route + "empirical_p_value"]),
        )
    for row in pairs.itertuples():
        u, v = x[row.tumor_rna_axis].values, y[row.cell_line_program].values

        def exact(z):
            dot = u @ z
            return (abs(dot), np.sign(dot) * dot, np.sign(dot * u[0] * z[0]))

        counts = sum(np.array(exact(v[list(order)])) >= exact(v) for order in orders)
        assert list(counts) == [
            row.exceedances,
            row.spearman_exceedances,
            row.top_loading_exceedances,
        ]


def test_tumor_native_handoff_and_orientation(disposable, monkeypatch):
    from pancancer_epigenetics import phase2_normalization as norm

    for attr in ("expression", "tumor_programs"):
        directory = disposable / attr
        directory.mkdir()
        monkeypatch.setattr(Paths, attr, directory)
    registry = json.loads(Paths.artifact_registry.read_bytes())
    native = h.p2.artifact_paths(205)
    for key, path in (native | h.p2.artifact_paths(206)).items():
        registry["artifacts"][key]["path"] = path.relative_to(disposable).as_posix()

    def store(name, value, number=205):
        key = f"phase2.{number}.{name}"
        path = h.p2.artifact_paths(number)[key]
        if isinstance(value, dict):
            path.write_text(json.dumps(value))
        elif path.suffix == ".h5":
            with h5py.File(path, "w") as handle:
                handle["logcpm"] = value
                handle["logcpm"].attrs["orientation"] = "genes_x_samples"
        else:
            value.to_csv(path, index=False)
        record = h.p2.file_record(path)
        registry["artifacts"][key].update(
            **record, shape=None if isinstance(value, dict) else list(value.shape)
        )
        return record

    arms, _, tumor, _ = inputs(1, 6)
    catalog = arms[h.PAIR].assign(
        sex_sensitivity_status="RETAINED", sex_sensitivity_reason="stable discovery-scale residual"
    )
    samples = pd.DataFrame(
        dict(
            final_sample_column_index=range(4),
            case_submitter_id=[f"TCGA-AA-000{i}" for i in range(4)],
            sample_submitter_id=[f"TCGA-AA-000{i}-01" for i in range(4)],
            project_id="project",
            methylation_platform=[h.p2.HM450] * 3 + [h.p2.HM27],
        )
    )
    tumor["matrix_row_index"] = range(6)
    genes = tumor[["gene_id", "gene_name", "matrix_row_index"]]
    probes = pd.DataFrame({key: range(6) for key in h.p2.PROBE_COLUMNS})
    probes["probe_id"] = ["probe" + str(i) for i in range(6)]
    probes["METH_IC001"], probes["METH_IC002"] = range(6), range(6, 12)
    rna = samples.assign(RNA_IC081=[1.0, 2.0, 3.0, 4.0])
    meth = samples.iloc[:3].assign(METH_IC001=[1.0, 3.0, 5.0], METH_IC002=[0.0, -2.0, 2.0])
    signed = h.p2.candidate_identities(catalog, (rna, meth, tumor, probes))
    receipt = fixture_receipt(signed)
    for name in (
        "median_project_correlation",
        "direction_consistency",
        "minimum_nmf_concordance",
    ):
        catalog[name] = 0.5
    sources = {
        k: registry["artifacts"][k]
        for k in (*h.p2.artifact_paths(203), *h.p2.artifact_paths(204))
    }
    store("candidate_pair_catalog", catalog)
    store("rna_candidate_scores", rna)
    store("methylation_candidate_scores", meth)
    store("rna_candidate_gene_loadings", tumor)
    store("methylation_candidate_probe_loadings", probes)
    for name in ("project_correlations", "sex_sensitivity_correlations"):
        store(name, catalog)
    exchange = {
        k: store("rna_program_discovery_" + k + "_metadata", table)
        for k, table in (("gene", genes), ("sample", samples))
    }
    matrix = store(
        "rna_program_discovery_expression", np.arange(24.0, dtype=float).reshape(6, 4)
    )
    normalization = dict(
        source_artifacts=sources,
        normalization=norm.NORMALIZATION,
        shape=[6, 4],
        dtype="float64",
        orientation="genes_x_samples",
        axes=norm.exchange_axes(genes, samples),
        exchange_files={"genes": exchange["gene"], "samples": exchange["sample"]},
        versions=norm.R_VERSIONS,
        outputs={"expression": matrix},
    )
    store(
        "program_discovery_metadata",
        dict(
            sex_at_birth_sensitivity={"decision": receipt},
            source_artifacts=sources,
            rna_normalization=normalization,
        ),
    )
    evidence = catalog.assign(
        lopo_absolute_shift=0.2,
        bootstrap_direction_preservation_fraction=0.8,
        confounder_maximum_absolute_shift=0.1,
        plate_median_absolute_shift=0.2,
        plate_project_direction_preservation_fraction=0.7,
        rna_seed_median=0.8,
        rna_subsample_median=0.9,
        methylation_seed_median=0.8,
        methylation_subsample_median=0.7,
        lopo_direction_preserved_all=True,
        confounder_direction_preserved_all=False,
    )
    store("robustness_evidence", evidence, 206)

    def bind():
        store(
            "robustness_metadata",
            {
                "profile": fixture_profile(signed,h.identity(receipt["decision"])),
                "source_artifacts": sources
                | {k: registry["artifacts"][k] for k in native}
            },
            206,
        )
        Paths.artifact_registry.write_text(json.dumps(registry))

    bind()
    with ExitStack() as stack:
        accepted = h.tumor_inputs(stack, registry)[0]
    assert accepted.pair_sha256.tolist() == [r["pair_sha256"] for r in signed]
    tumor["RNA_IC081"] *= -1
    store("rna_candidate_gene_loadings", tumor)
    bind()
    with ExitStack() as stack, pytest.raises(ValueError, match="fingerprints"):
        h.tumor_inputs(stack, registry)


def test_mixed_support_round_trip(disposable):
    arms, robust, tumor, cell = inputs(2, 40)
    cell = cell.drop(columns=[robust.program_id.iloc[-1]])
    robust = robust.iloc[:1]
    bundle, _, _ = h.comparison(arms, robust, tumor, cell, draws=99)
    assert bundle[-1]["supported"] == 1
    assert len(bundle[1]) == 2 and len(bundle[3]) == 3
    assert h.publish(400, bundle, {}) == 5
    release, _ = h.read_release(400, {})
    h.comparison(arms, robust, tumor, cell, previous=release, draws=99)
    release[1].loc[0, "orientation_multiplier"] *= -1
    with pytest.raises(AssertionError):
        h.comparison(arms, robust, tumor, cell, previous=release, draws=99)


def fixture_profile(rows,parent):
    graph = h.tumor_profile.dependence(rows)
    body = dict(schema=2,branch="primary",parent=parent,graph=graph,route="eligible" if rows else "empty",
                evidence={r["pair_sha256"]:dict(arm=r,family=graph["family"][r["pair_sha256"]],
                    flags=["fixture"],eligibility="eligible_with_limitations",hm27="METHOD_LIMITED") for r in rows})
    return dict(body,sha256=h.identity(body))


def fixture_receipt(rows):
    import hashlib
    packet = dict(candidates=rows)
    packet["evidence_sha256"]=hashlib.sha256(json.dumps(packet,sort_keys=True).encode()).hexdigest()
    native = dict(packet=packet,discovery=[dict(r,direction=1) for r in rows])
    binding = dict(rules=h.method205.RULES,branch="primary")
    matched = {r["pair_sha256"]:dict(matched=dict(baseline=dict(passes=True),
        adjusted=dict(median=.4,passes=True,consistency=1.),intervals=dict(b=[.2,.4],a=[.2,.4]),
        lopo=dict(x=dict(adjusted=dict(median=.3),baseline=dict(median=.4)))),
        interaction=dict(annotation="SEX_INTERACTION_NOT_DETECTED")) for r in rows}
    def pin(b,obj):
        return h.identity(dict(schema=1,complete=True,binding=b,output=h.identity(obj)))
    first=pin(binding,native)
    pins=dict(native=first,matched=pin(dict(binding,native=first),matched))
    return dict(native=native,matched=matched,candidates=rows,
        decision=h.method205.disposition(native,matched,binding,pins))
