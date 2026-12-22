"""Candidate exclusion predicate for boundary testing only. Never imported by eligibility code."""


def proposed_exclusion(*, signed_rule, applies_to_arm, verified_defect, invalid_measurement,
                       unresolved_conflict=False, attenuation=None):
    """Only a ratified, authenticated source-level defect could make an arm unusable."""
    return (signed_rule is True and applies_to_arm is True and verified_defect is True
            and invalid_measurement is True and unresolved_conflict is False)

