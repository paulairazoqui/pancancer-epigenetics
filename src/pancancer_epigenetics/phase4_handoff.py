"""Guarded native inputs and transactional 400/401 releases."""

from contextlib import ExitStack
import json

import h5py
import numpy as np
import pandas as pd

from pancancer_epigenetics import consensus, correspondence as corr, discovery
from pancancer_epigenetics import phase2_programs as p2, phase3_reconstruction as p3
from pancancer_epigenetics.phase2_normalization import (
    authenticate_rna_handoff,
    check_rna_matrix,
)
from pancancer_epigenetics.phase2_reconstruction import (
    Reconstruction,
    declared_artifact,
    verify_identity,
    verify_shape,
)
from pancancer_epigenetics.utils.artifact_registry import load_artifact_registry
from pancancer_epigenetics.utils.file_checks import calculate_sha256, read_guard
from pancancer_epigenetics.utils.paths import Paths
from pancancer_epigenetics.runner_outcomes import family_status

from . import method205, tumor_profile
from .current_evidence import identity

NOTEBOOK = {
    400: "notebooks/phase4_consensus_programs/400_cross_system_program_comparison.ipynb",
    401: "notebooks/phase4_consensus_programs/401_consensus_program_construction.ipynb",
}
OUTPUTS = {
    400: (
        "cross_system_shared_gene_universe",
        "cross_system_pairwise_matching_metrics",
        "cross_system_correspondence_summary",
        "cross_system_tumor_arm_handoff",
        "cross_system_comparison_metadata",
    ),
    401: (
        "consensus_transcriptomic_program_catalog",
        "consensus_transcriptomic_gene_weights",
        "consensus_tumor_scores",
        "consensus_cellline_scores",
        "consensus_tumor_arm_context",
        "consensus_construction_metadata",
    ),
}
FIDELITY = "data/processed/consensus_programs/401_native_score_fidelity.csv"
PAIR = p2.PAIR_COLUMNS
COMPONENTS = [*PAIR, "pair_sha256"]
SCHEMA = "shared-transcriptomic-loading.v1"


def paths(number):
    result = {}
    for name in OUTPUTS[number]:
        extension = (
            "parquet"
            if name.endswith("_scores")
            else ("json" if name.endswith("_metadata") else "csv")
        )
        result[f"phase4.{number}.{name}"] = (
            Paths.consensus_programs / f"{number}_{name}.{extension}"
        )
    return result


def identities(records):
    return {
        key: {field: row[field] for field in ("shape", "size_bytes", "sha256")}
        for key, row in records.items()
    }


def declarations(number, registry):
    records = {
        key: declared_artifact(registry, key, NOTEBOOK[number], path, Paths.root)
        for key, path in paths(number).items()
    }
    if set(records) != {
        k
        for k, r in registry["artifacts"].items()
        if r["producer"].get("path") == NOTEBOOK[number]
    }:
        raise ValueError("Incomplete Phase 4 declarations")
    return records


def publish(number, bundle, parents):
    *frames, info = bundle
    targets = paths(number)
    declarations(number, load_artifact_registry(Paths.artifact_registry))
    rebuild = Reconstruction(
        NOTEBOOK[number],
        "PANCANCER_REBUILD_PHASE4",
        Paths.artifact_registry,
        Paths.root,
        phase=4,
    )
    try:
        outputs, evidence, extras = {}, {}, {}
        for (key, path), frame in zip(list(targets.items())[:-1], frames, strict=True):
            candidate = rebuild.stage(path)
            if path.suffix == ".parquet":
                frame.to_parquet(candidate, index=False)
                p3.require_same_rows(pd.read_parquet(candidate), frame)
            else:
                frame.to_csv(candidate, index=False)
                p3.verify_csv(candidate, frame)
            outputs[key] = (path, frame.shape)
            evidence[path] = p2.file_record(path, candidate=candidate)
        if number == 401:
            fidelity = frames[0][[consensus.ID, *consensus.FIDELITY]]
            path = Paths.root / FIDELITY
            candidate = rebuild.stage(path)
            fidelity.to_csv(candidate, index=False)
            p3.verify_csv(candidate, fidelity)
            extras[path] = dict(
                p2.file_record(path, candidate=candidate), shape=list(fidelity.shape)
            )
        metadata = dict(
            info,
            schema=SCHEMA,
            parents=parents,
            outputs={
                key: dict(evidence[path], shape=list(shape))
                for key, (path, shape) in outputs.items()
            },
            companions=[*extras.values()],
        )
        key = next(reversed(targets))
        path = targets[key]
        candidate = rebuild.stage(path)
        candidate.write_text(
            json.dumps(metadata, indent=2, allow_nan=False), encoding="utf8"
        )
        if json.loads(candidate.read_bytes()) != metadata:
            raise ValueError("Invalid metadata serialization")
        evidence[path] = p2.file_record(path, candidate=candidate)
        outputs[key] = (path, None)
        return rebuild.publish(
            outputs,
            identities=evidence,
            companions=tuple(extras),
            companion_identities=extras,
        )
    finally:
        rebuild.release_lock()


def read_release(number, parents):
    """Authenticate the entire family, including header-only interfaces."""
    journal = Reconstruction.journal_path(Paths.artifact_registry, NOTEBOOK[number])
    with ExitStack() as stack:
        stack.enter_context(p3._lock_artifact_registry(journal))
        if journal.exists():
            raise RuntimeError("Unresolved Phase 4 publication")
        stack.enter_context(read_guard(Paths.artifact_registry))
        records = declarations(number, load_artifact_registry(Paths.artifact_registry))
        objects, outputs = [], {}
        for key, path in paths(number).items():
            stack.enter_context(read_guard(path))
            record = records[key]
            verify_identity(path, record)
            if path.suffix == ".json":
                value = json.loads(path.read_bytes())
            else:
                value = (
                    pd.read_parquet(path)
                    if path.suffix == ".parquet"
                    else p3.read_csv(
                        path,
                        dtype={
                            col: str
                            for col in (
                                "gene_symbol",
                                "tumor_gene_id",
                                "tumor_gene_name",
                                "cell_line_gene_id",
                                "pair_sha256",
                                *PAIR,
                                corr.AXIS,
                                corr.CELL,
                                "matched_cell_line_program",
                                consensus.ID,
                            )
                        },
                    )
                )
                outputs[key] = dict(p2.file_record(path), shape=list(value.shape))
            verify_shape(value, record, path)
            objects.append(value)
        extras = []
        if number == 401:
            path = Paths.root / FIDELITY
            stack.enter_context(read_guard(path))
            frame = objects[0][[consensus.ID, *consensus.FIDELITY]]
            p3.verify_csv(path, frame)
            extras.append(dict(p2.file_record(path), shape=list(frame.shape)))
        info = objects[-1]
        if (
            info["schema"] != SCHEMA
            or info["parents"] != parents
            or info["outputs"] != outputs
            or info["companions"] != extras
        ):
            raise ValueError("Stale or inconsistent Phase 4 release")
        return objects, identities(records)


def tumor_inputs(stack, registry):
    for number in (205, 206):
        for path in p2.artifact_paths(number).values():
            stack.enter_context(read_guard(path))
    native = p2.registered_bundle(registry, 205, inputs=True)
    robustness = p2.registered_bundle(registry, 206, inputs=True)
    records = native | robustness

    def read(name, number=205):
        key = f"phase2.{number}.{name}"
        path = p2.artifact_paths(number)[key]
        if path.suffix == ".json":
            return p2.read_registered(path, records[key])
        table = p3.read_csv(path)
        verify_shape(table, records[key], path)
        return table

    metadata = read("program_discovery_metadata")
    sources = metadata["source_artifacts"]
    if set(sources) != set(p2.artifact_paths(203)) | set(p2.artifact_paths(204)):
        raise ValueError("Incomplete 205 source provenance")
    p2.recheck_sources(sources)
    if read("robustness_metadata", 206)["source_artifacts"] != sources | native:
        raise ValueError("Incompatible 206 parents")
    catalog = read("candidate_pair_catalog")
    p3.require_key(catalog, *PAIR[1:])
    if not catalog.sex_sensitivity_status.isin([*method205.stats.PRIMARY, "INDETERMINATE","SEX_SENSITIVE_SECONDARY"]).all():
        raise ValueError("Unknown sex-sensitivity decision")
    tables = [
        read(n)
        for n in (
            "rna_candidate_scores",
            "methylation_candidate_scores",
            "rna_candidate_gene_loadings",
            "methylation_candidate_probe_loadings",
        )
    ]
    rna, meth, loadings, probes = tables
    for name, prefix, native_scores, native_loadings in (
        ("rna_component", "RNA_IC", rna, loadings),
        ("methylation_component", "METH_IC", meth, probes),
    ):
        expected = catalog[name].drop_duplicates().tolist()
        for table in (native_scores, native_loadings):
            if [col for col in table if col.startswith(prefix)] != expected:
                raise ValueError("Incompatible tumor component order")
    decision = metadata["sex_at_birth_sensitivity"]["decision"]
    p2.validate_published_decision(decision, catalog, tables)
    signed = pd.DataFrame(decision["candidates"],columns=COMPONENTS)
    retained = catalog.loc[catalog.sex_sensitivity_status.isin(method205.selected(decision))]
    evidence = read("robustness_evidence", 206)
    for frame in (retained, evidence):
        p3.require_key(frame, "candidate_pair")
    p3.require_same_rows(
        retained[PAIR].sort_values(PAIR),
        evidence[PAIR].sort_values(PAIR),
        check_dtype=False,
    )
    common = [
        "median_project_correlation",
        "direction_consistency",
        "minimum_nmf_concordance",
    ]
    p3.require_same_rows(
        retained.sort_values(PAIR)[common], evidence.sort_values(PAIR)[common]
    )
    required = [
        *common,
        "lopo_absolute_shift",
        "bootstrap_direction_preservation_fraction",
        "confounder_maximum_absolute_shift",
        "plate_median_absolute_shift",
        "plate_project_direction_preservation_fraction",
        "rna_seed_median",
        "rna_subsample_median",
        "methylation_seed_median",
        "methylation_subsample_median",
    ]
    if len(evidence):
        discovery.finite(evidence[required])
        for name in (
            "lopo_direction_preserved_all",
            "confounder_direction_preserved_all",
        ):
            if evidence[name].dtype.kind != "b" or evidence[name].isna().any():
                raise ValueError("Incomplete tumor robustness flags")
    arms = retained.merge(signed, on=PAIR, validate="one_to_one").merge(
        evidence, on=PAIR, validate="one_to_one", suffixes=("", "_206")
    )
    genes, samples = [
        read("rna_program_discovery_" + n + "_metadata") for n in ("gene", "sample")
    ]
    shape = authenticate_rna_handoff(
        metadata["rna_normalization"], native, sources, genes, samples
    )
    path = p2.artifact_paths(205)["phase2.205.rna_program_discovery_expression"]
    check_rna_matrix(path, shape)
    p2.validate_samples(samples)
    p3.require_same_rows(rna[p2.SAMPLE_COLUMNS], samples[p2.SAMPLE_COLUMNS])
    p3.require_same_rows(
        meth[p2.SAMPLE_COLUMNS],
        samples.loc[samples.methylation_platform.eq(p2.HM450), p2.SAMPLE_COLUMNS],
    )
    p3.require_key(genes, "gene_id")
    p3.require_key(probes, "probe_id")
    indices = p2.ordered_rows(loadings.filtered_matrix_row_index, len(genes))
    p3.require_same_rows(loadings[genes.columns], genes.iloc[indices])
    for col in PAIR:
        discovery.identifiers(arms[col])
    if len(arms) != len(retained):
        raise ValueError("Incomplete signed evidence")
    profile = read("robustness_metadata",206)["profile"]
    if profile["branch"]!=decision["decision"]["binding"]["branch"]:
        raise ValueError("Wrong analysis branch")
    parent = identity(decision["decision"])
    tumor_profile.labels(profile,arms,parent)
    arms.attrs.update(profile=profile,decision_parent=parent)
    return arms, loadings, rna, path, identities(records)


def cell_inputs():
    sensitivity = discovery.artifact(discovery.SENSITIVITY)
    reference = discovery.authenticate_reference(sensitivity=sensitivity)
    scores, loadings, associations, meta = [
        discovery.artifact("phase3.310." + name)
        for name in (
            "ica_program_scores",
            "ica_program_loadings",
            "program_phenotype_associations",
            "program_discovery_metadata",
        )
    ]
    selected = discovery.validate_screen(
        scores, associations, meta, reference, sensitivity
    )
    programs = selected.program_id.tolist()
    screen = meta["phenotype_association"]
    if (
        meta["n_components"] != 50
        or meta["n_discovery_genes"] != len(loadings)
        or list(loadings) != ["gene", *associations.program_id]
        or screen["candidates"] != programs
        or screen["family"]
        != associations.loc[associations.is_recoverable, "program_id"].tolist()
    ):
        raise ValueError("Invalid discovery axes or screening family")
    expression = discovery.artifact(discovery.EXPRESSION)
    if expression.ModelID.tolist() != scores.ModelID.tolist() or not set(
        loadings.gene
    ).issubset(expression.columns.drop("ModelID")):
        raise ValueError("Incompatible cell expression or scores")
    discovery.finite(loadings.drop(columns="gene"))
    robust = discovery.artifact("phase3.311.program_robustness_summary")
    info = discovery.artifact("phase3.311.program_robustness_metadata")
    parents = discovery.selection_inputs(meta)
    if (
        info["reference"] != reference
        or info["parents"] != parents
        or info["outputs"] != discovery.parents("phase3.311.program_robustness_summary")
        or info["analysis_scope"]["candidate_program_ids"] != programs
        or info["program_categories"]
        != robust.set_index("program_id").robustness_category.to_dict()
        or robust.program_id.tolist() != programs
    ):
        raise ValueError("Stale robustness evidence")
    if programs:
        discovery.identifiers(robust.robustness_category)
        if (
            not robust.robustness_category.isin(info["classification_hierarchy"]).all()
            or robust[consensus.FLAGS[:5]].isna().any().any()
        ):
            raise ValueError("Incomplete 311 qualifications")
    cols = ["program_id", "discovery_rho", "program_status", "cross_method_convergent"]
    p3.require_same_rows(
        robust[cols],
        selected.rename(columns={"spearman_rho": "discovery_rho"})[cols],
        check_dtype=False,
    )
    return (
        robust,
        loadings,
        scores,
        expression,
        discovery.parents(
            *(
                key
                for key in p3.OUTPUT_PATHS
                if key.split(".")[1]
                in {"302", "303", "306", "307", "308", "309", "310", "311"}
            )
        ),
    )


def comparison(arms, robust, tumor, cell, *, previous=None, draws=corr.DRAWS):
    axes = sorted(arms.rna_component.unique())
    programs = robust.program_id.tolist()
    shared, x, y = corr.align(tumor, cell, axes, programs)
    if previous is None:
        pairs, summary = corr.compare(x, y, draws=draws)
    else:
        # Reconcile the full observed grid and the three recorded families.
        # This path never redraws the permutation reference.
        observed = previous[1]
        if axes and programs:
            values = corr.observed(x, y)
            p3.require_same_rows(observed[list(values)], pd.DataFrame(values))
        pairs, summary = corr.classify(observed, axes, programs, draws)
    groups = arms.groupby("rna_component")
    summary["tumor_arm_count"] = summary[corr.AXIS].map(groups.size())
    summary["tumor_candidate_pairs"] = summary[corr.AXIS].map(
        groups.candidate_pair.agg(lambda x: ";".join(sorted(x)))
    )
    for flag in consensus.FLAGS:
        summary["cell_line_" + flag] = summary[corr.CELL].map(
            robust.set_index("program_id")[flag]
        )
    linked = arms.merge(
        summary.rename(
            columns={corr.AXIS: "rna_component", corr.CELL: "matched_cell_line_program"}
        ),
        on="rna_component",
        how="left",
        validate="many_to_one",
    )
    supported = int(summary.correspondence_class.eq(corr.FULL).sum())
    meta = {
        "family_status": family_status(
            len(axes) * len(programs),
            len(pairs),
            int(pairs.primary_fdr_supported.sum()),
        ),
        "axes": axes,
        "programs": programs,
        "hypotheses_per_family": len(pairs),
        "permutation_count": draws if len(pairs) else 0,
        "seed": corr.SEED,
        "reference": "common row permutation, restart default_rng per statistic, inclusive plus-one",
        "families": ["absolute Pearson", "oriented Spearman", "signed extremes"],
        "adjustment": "BH separately at q < 0.05" if len(pairs) else "not_applicable",
        "extremes": "D09 descending magnitude, ascending destination symbol",
        "primary_k": (len(x) + 9) // 10,
        "descriptive_k": (len(x) + 19) // 20,
        "state": (
            "no_eligible_pairs"
            if not len(pairs)
            else "supported" if supported else "tested_none_supported"
        ),
        "empty_sides": [
            side for side, names in (("tumor", axes), ("cell", programs)) if not names
        ],
        "supported": supported,
        "tumor_genes": len(tumor),
        "cell_genes": len(cell),
        "shared_genes": len(x),
        "tumor_excluded": len(tumor) - len(x),
        "cell_excluded": len(cell) - len(x),
        "limitations": corr.LIMITS,
        "signed_arms": arms[COMPONENTS].to_dict("records"),
    }
    if previous is not None:
        for actual, expected in zip(
            previous[:4], (shared, pairs, summary, linked), strict=True
        ):
            p3.require_same_rows(actual, expected, check_dtype=False)
        if any(previous[-1][key] != value for key, value in meta.items()):
            raise ValueError("Stale correspondence policy or axes")
    return (shared, pairs, summary, linked, meta), x, y


def build_consensus(
    stack, parents, arms, robust, tumor, cell, rna, h5, scores, expression
):
    previous, records = read_release(400, parents)
    (mapping, _, summary, linked, policy), x, y = comparison(
        arms, robust, tumor, cell, previous=previous
    )
    profile = arms.attrs["profile"]
    labels = tumor_profile.labels(profile,arms,arms.attrs["decision_parent"])
    decision = dict(profile=profile["sha256"], branch=profile["branch"],
                    source=parents["phase2.206.robustness_metadata"], counts=profile["graph"]["counts"])
    reviewed = pd.DataFrame(previous[-1]["signed_arms"], columns=COMPONENTS)
    linked = consensus.annotate(linked, labels, reviewed)
    rows = (
        tumor.set_index("gene_id")
        .loc[mapping.tumor_gene_id, "filtered_matrix_row_index"]
        .to_numpy()
    )
    order = np.argsort(rows)
    with h5py.File(h5, "r") as handle:
        values = handle["logcpm"][rows[order], :][np.argsort(order)].T
    tumor_expression = pd.DataFrame(
        values, index=rna.case_submitter_id, columns=mapping.gene_symbol
    )
    cell_expression = expression.set_index("ModelID")[
        mapping.cell_line_gene_id.tolist()
    ].copy()
    cell_expression.columns = mapping.gene_symbol
    systems = {
        "tumor": (rna[p2.SAMPLE_COLUMNS], rna, tumor_expression),
        "cell_line": (expression[["ModelID"]], scores, cell_expression),
    }
    bundle = consensus.construct(
        summary, linked, mapping, x, y, tumor, cell, systems, robust
    )
    bundle[-1].update(
        classification_review=decision,
        comparison_state=policy["state"],
        applicability="qualified" if policy["supported"] else "not_applicable",
        gene_map=records["phase4.400.cross_system_shared_gene_universe"],
    )
    return bundle, parents | records


def run(number):
    """The definitive preflight holds the complete input leases through closure."""
    with ExitStack() as stack:
        registry = load_artifact_registry(Paths.artifact_registry)
        arms, tumor, rna, h5, tumor_records = tumor_inputs(stack, registry)
        robust, cell, scores, expression, cell_records = cell_inputs()
        parents = tumor_records | cell_records
        if number == 400:
            bundle, _, _ = comparison(arms, robust, tumor, cell)
        elif number == 401:
            bundle, parents = build_consensus(
                stack, parents, arms, robust, tumor, cell, rna, h5, scores, expression
            )
        else:
            raise ValueError("Unknown release")
        count = publish(number, bundle, parents)
        print(bundle[-1]["state"])
        return count


def current_catalog():
    return current_release()[0].to_dict("records")


def current_release():
    """Canonical transport verifies the frozen family, including its 400 gene map."""
    with read_guard(Paths.artifact_registry):
        registry = load_artifact_registry(Paths.artifact_registry)
        keys = [
            *p2.artifact_paths(205),
            *p2.artifact_paths(206),
            *(
                k
                for k in p3.OUTPUT_PATHS
                if k.split(".")[1]
                in {"302", "303", "306", "307", "308", "309", "310", "311"}
            ),
        ]
        expected = identities({k: registry["artifacts"][k] for k in keys})
        comparison_bundle, records = read_release(400, expected)
        bundle, _ = read_release(401, expected | records)
        catalog, weights, tumor, cell, context, metadata = bundle
        order = catalog[consensus.ID].tolist()
        symbols = comparison_bundle[0].gene_symbol.tolist()
        if (
            metadata["catalog_order"] != order
            or metadata["consensus_program_count"] != len(order)
            or metadata["gene_axis"] != symbols
            or metadata["arm_count"] != len(context)
            or metadata["classification_review"]["source"] != expected["phase2.206.robustness_metadata"]
            or not metadata["classification_review"]["profile"]
            or (len(context) and not context.source_provenance.eq(metadata["classification_review"]["profile"]).all())
            or list(tumor) != [*p2.SAMPLE_COLUMNS, *order]
            or list(cell) != ["ModelID", *order]
            or weights[consensus.ID].tolist() != [pid for pid in order for _ in symbols]
            or weights.gene_symbol.tolist() != symbols * len(order)
        ):
            raise ValueError("Inconsistent consensus transport")
        if not order and metadata["state"] != "no_supported_events":
            raise ValueError("Unverified empty catalog")
        return bundle
