"""Flux bounds and validation for Stage 4.0."""
from __future__ import annotations

from typing import Dict, List, Tuple

from .models import BoundProvenance, BoundSource, FBAModel, FBAReaction, FBAValidationIssue


def apply_bounds(model: FBAModel, user_bounds: Dict[str, Dict[str, object]] | None = None, diagnostic_bounds: bool = False) -> Tuple[List[BoundProvenance], List[FBAValidationIssue]]:
    issues: List[FBAValidationIssue] = []
    provenance: List[BoundProvenance] = []
    user_bounds = user_bounds or {}

    for rxn in model.reactions:
        if rxn.excluded:
            continue
        ub_spec = user_bounds.get(rxn.id)
        if ub_spec:
            lb = ub_spec.get("lower_bound", None)
            ub = ub_spec.get("upper_bound", None)
            source = str(ub_spec.get("source") or BoundSource.USER_DEFINED.value)
            reason = str(ub_spec.get("reason") or "User-defined bounds for this run")
            prov = ub_spec.get("provenance") if isinstance(ub_spec.get("provenance"), list) else []
            rxn.lower_bound = float(lb) if lb is not None else None
            rxn.upper_bound = float(ub) if ub is not None else None
            provenance.append(BoundProvenance(
                reaction_id=rxn.id,
                lower_bound=rxn.lower_bound,
                upper_bound=rxn.upper_bound,
                source=BoundSource.USER_DEFINED if source == BoundSource.USER_DEFINED.value or diagnostic_bounds else BoundSource(source),
                reason=reason,
                provenance=prov,
                limitations=["Bounds were explicitly provided by user/request; not curated physiological defaults"],
            ))
            continue

        # No silent defaults. Unknown/incomplete bounds make reaction non-runnable for FBA.
        if rxn.lower_bound is None or rxn.upper_bound is None:
            provenance.append(BoundProvenance(
                reaction_id=rxn.id,
                lower_bound=rxn.lower_bound,
                upper_bound=rxn.upper_bound,
                source=BoundSource.DEFAULT_DISABLED,
                reason="No explicit bounds provided; unknown bounds are not auto-filled",
                limitations=["Reaction excluded from FBA optimization unless explicit bounds are provided"],
            ))
            rxn.excluded = True
            rxn.exclusion_reason = "missing explicit flux bounds"
            issues.append(FBAValidationIssue(
                severity="warning",
                code="MISSING_BOUNDS",
                message="Reaction has no explicit flux bounds; excluded from FBA run",
                reaction_id=rxn.id,
            ))

    return provenance, issues


def validate_bounds(model: FBAModel) -> List[FBAValidationIssue]:
    issues: List[FBAValidationIssue] = []
    for rxn in model.reactions:
        if rxn.excluded:
            continue
        lb, ub = rxn.lower_bound, rxn.upper_bound
        if lb is None or ub is None:
            issues.append(FBAValidationIssue(severity="error", code="MISSING_BOUNDS", message="Active reaction missing bounds", reaction_id=rxn.id))
            continue
        if lb > ub:
            issues.append(FBAValidationIssue(severity="error", code="INVALID_BOUNDS", message=f"lower_bound > upper_bound ({lb} > {ub})", reaction_id=rxn.id))
        if lb != lb or ub != ub:  # NaN
            issues.append(FBAValidationIssue(severity="error", code="NON_FINITE_BOUNDS", message="Bounds contain NaN", reaction_id=rxn.id))
        if abs(lb) == float('inf') or abs(ub) == float('inf'):
            issues.append(FBAValidationIssue(severity="warning", code="INFINITE_BOUNDS", message="Infinite bounds may cause unboundedness", reaction_id=rxn.id))
        direction = str(rxn.direction or "UNKNOWN").upper()
        reversibility = str(rxn.reversibility or "UNKNOWN").upper()
        if direction == "UNKNOWN" or reversibility == "UNKNOWN":
            # Allowed only as user-defined explicit bounds; warn that direction is unknown.
            issues.append(FBAValidationIssue(severity="warning", code="UNKNOWN_DIRECTION", message="Reaction direction/reversibility unknown; bounds must be explicitly justified by user/curation", reaction_id=rxn.id))
        if direction in {"LEFT_TO_RIGHT", "FORWARD"} and lb < 0:
            issues.append(FBAValidationIssue(severity="warning", code="BOUND_DIRECTION_MISMATCH", message="Irreversible forward reaction has negative lower bound", reaction_id=rxn.id))
        if direction in {"RIGHT_TO_LEFT", "REVERSE"} and ub > 0:
            issues.append(FBAValidationIssue(severity="warning", code="BOUND_DIRECTION_MISMATCH", message="Irreversible reverse reaction has positive upper bound", reaction_id=rxn.id))
    return issues
