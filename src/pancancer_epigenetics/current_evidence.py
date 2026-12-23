"""Immutable per-attempt scientific evidence. No runner state or publication privileges."""
import json
import os
import re
from hashlib import sha256

from .utils.file_checks import read_guard


def encode(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def identity(obj):
    return sha256(encode(obj)).hexdigest()


def validate(packet):
    body = dict(packet)
    actual = body.pop("evidence_sha256")
    if sha256(json.dumps(body, sort_keys=True, allow_nan=False).encode()).hexdigest() != actual:
        raise ValueError("Invalid current 205 evidence")
    items = body["candidates"]
    for field in ("candidate_pair", "pair_sha256"):
        if len({row[field] for row in items}) != len(items):
            raise ValueError("Duplicate candidate")
    if any(not re.fullmatch("[0-9a-f]{64}", r["pair_sha256"]) for r in items):
        raise ValueError("Invalid pair digest")
    if len({(r["rna_component"], r["methylation_component"]) for r in items}) != len(items):
        raise ValueError("Repeated component pair")
    return actual


def context(runner, attempt):
    return dict(run=runner.directory.name, attempt=attempt["id"], policy=runner.policy_pin,
                preparation=identity(attempt["prepared"]), stage="205")


def seal(folder, binding, payload):
    """Exclusive append. Commit last. An orphan cannot be promoted or overwritten."""
    folder.mkdir()
    data = encode(payload)
    receipt = dict(schema=1, complete=True, binding=binding, output=sha256(data).hexdigest())
    for name, content in [("evidence.json", data), ("complete.json", encode(receipt))]:
        with (folder/name).open("xb") as f:
            f.write(content)
            f.flush()
            os.fsync(f.fileno())
    return identity(receipt)


def load(folder, binding, trusted_pin):
    """Require independent authenticated receipt pin and freshly reverified binding."""
    with read_guard(folder/"complete.json") as f:
        data = f.read()
    if not trusted_pin or sha256(data).hexdigest() != trusted_pin:
        raise PermissionError("Unpinned or changed receipt")
    with read_guard(folder/"evidence.json") as f:
        payload = f.read()
    if data != encode(dict(schema=1, complete=True, binding=binding, output=sha256(payload).hexdigest())):
        raise ValueError("Incompatible checkpoint or changed payload")
    return json.loads(payload)


def observations(ns):
    """Small supplemental tables only. Keep the native packet byte semantics intact."""
    import numpy as np

    def records(table):
        return table.astype(object).where(table.notna(), None).to_dict("records")

    names = list(ns["methylation_chromosome_names"])
    components = list(ns["methylation_hm450_ica_component_names"])
    fractions = ns["selected_probe_chromosome_fractions"]
    powers = ns["methylation_ica_chromosome_power_fraction"]
    chromosomes = {}
    for comp in sorted(ns["candidate_methylation_components"]):
        chromosomes[comp] = {}
        for name in ("chrX", "chrY"):
            power = float(powers[components.index(comp), names.index(name)]) if name in names else 0.
            expected = float(fractions.get(name, 0))
            chromosomes[comp][name] = dict(power=power, expected=expected,
                                           enrichment=power/expected if expected else None)
    meta = ns["sex_sensitivity_metadata"]
    counts = meta.groupby(["project_id", "sex_at_birth"], observed=True).size().reset_index(name="n")
    if len(meta) != counts.n.sum() or (counts.n < 20).any():
        raise ValueError("Inconsistent matched groups")
    effects = []
    for project, group in (meta.groupby("project_id", observed=True) if len(ns["cross_omic_candidate_pairs"]) else []):
        female = group.sex_at_birth.eq("female").to_numpy(dtype=float)
        for modality in ("rna", "methylation"):
            table = ns[modality+"_candidate_scores_sex"]
            if not table.index.equals(meta.index):
                raise ValueError("Unpaired subjects")
            for component in ns["cross_omic_candidate_pairs"][modality+"_component"].unique():
                values = table.loc[group.index, component].to_numpy(dtype=float)
                value = np.corrcoef(values, female)[0, 1]
                effects.append(dict(project_id=project, component=component,
                                    female_point_biserial=float(value) if np.isfinite(value) else None))
    return dict(chromosomes=chromosomes, groups=records(counts), effects=effects,
                discovery=records(ns["cross_omic_candidate_pairs"]),
                projects=records(ns["cross_omic_candidate_project_correlations"]))

