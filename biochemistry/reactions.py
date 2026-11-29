"""Reaction parsing and evidence enrichment.

KEGG equations and Rhea LR/RL/BI codes describe reaction equations.  Only
UniProt physiologicalReactions statements may set a physiological direction,
and the evidence stays attached to that claim.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Tuple

from .models import (
    BiochemicalReaction,
    CompoundRole,
    EnzymaticClaim,
    EnzymeRecord,
    EquationDirection,
    EvidenceClaim,
    EvidenceStatus,
    PhysiologicalDirection,
    Provenance,
    SourceName,
    StoichiometricItem,
)

_COEFFICIENT_RE = re.compile(r"^(?:(\d+|n)\s+)?([A-Za-z][A-Za-z0-9_]*)$")


def _as_provenance(items: List[Any]) -> List[Provenance]:
    return [
        item if isinstance(item, Provenance) else Provenance.model_validate(item)
        for item in items
    ]


def equation_direction(equation: str) -> EquationDirection:
    if "<=>" in equation:
        return EquationDirection.BIDIRECTIONAL
    if "=>" in equation:
        return EquationDirection.LEFT_TO_RIGHT
    if "<=" in equation:
        return EquationDirection.RIGHT_TO_LEFT
    return EquationDirection.UNKNOWN


def parse_equation(
    equation: str, compound_names: Optional[Dict[str, str]] = None
) -> Tuple[List[StoichiometricItem], List[StoichiometricItem]]:
    if "<=>" in equation:
        left, right = equation.split("<=>", 1)
    elif "=>" in equation:
        left, right = equation.split("=>", 1)
    elif "<=" in equation:
        left, right = equation.split("<=", 1)
    else:
        raise ValueError(f"unsupported equation: {equation}")

    def side(part: str, role: CompoundRole) -> List[StoichiometricItem]:
        items = []
        for token in part.split("+"):
            token = token.strip()
            if not token:
                continue
            match = _COEFFICIENT_RE.match(token)
            if not match:
                continue
            coefficient, compound_id = match.groups()
            items.append(
                StoichiometricItem(
                    compound_id=compound_id,
                    name=(compound_names or {}).get(compound_id),
                    coefficient=1.0 if coefficient in (None, "n") else float(coefficient),
                    role=role,
                    source=SourceName.KEGG,
                )
            )
        return items

    return side(left, CompoundRole.SUBSTRATE), side(right, CompoundRole.PRODUCT)


def target_role(reaction: BiochemicalReaction, target_id: str) -> CompoundRole:
    substrate = any(item.compound_id == target_id for item in reaction.substrates)
    product = any(item.compound_id == target_id for item in reaction.products)
    if substrate and product:
        return CompoundRole.BOTH
    if substrate:
        return CompoundRole.SUBSTRATE
    if product:
        return CompoundRole.PRODUCT
    return CompoundRole.UNKNOWN


def reaction_from_kegg(
    record: Dict[str, Any], compound_names: Optional[Dict[str, str]] = None
) -> BiochemicalReaction:
    equation = record.get("equation", "")
    substrates, products = parse_equation(equation, compound_names) if equation else ([], [])
    return BiochemicalReaction(
        id=record.get("id", ""),
        source=SourceName.KEGG,
        name=record.get("name", ""),
        equation=equation,
        definition=record.get("definition"),
        substrates=substrates,
        products=products,
        ec_numbers=record.get("ec_numbers", []),
        equation_direction=equation_direction(equation),
        provenance=_as_provenance(record.get("provenance", [])),
        limitations=[
            "KEGG equation arrows are equation notation, not measured flux",
            "physiological direction requires an explicit curated statement "
            "(searched separately in UniProt)",
        ],
    )


def _enzyme_from_uniprot(entry: Dict[str, Any]) -> EnzymeRecord:
    claims = []
    for claim in entry.get("catalytic_claims", []):
        claims.append(
            EnzymaticClaim.model_validate(claim)
            if isinstance(claim, dict)
            else claim
        )
    return EnzymeRecord(
        accession=entry.get("accession", ""),
        name=entry.get("name", ""),
        organism=entry.get("organism", ""),
        ec_numbers=entry.get("ec_numbers", []),
        sequence_length=entry.get("sequence_length"),
        url=entry.get("url", ""),
        catalytic_claims=claims,
        limitations=entry.get("limitations", []),
    )


def enrich_with_uniprot(
    reaction: BiochemicalReaction, uniprot_adapter: Any, limit: int = 2
) -> None:
    """Attach protein-specific catalytic claims for the reaction's EC numbers."""

    for ec in reaction.ec_numbers[:limit]:
        try:
            hits = uniprot_adapter.search_by_ec(ec, limit=1)
            if not hits:
                continue
            entry = uniprot_adapter.get(hits[0]["accession"])
        except Exception as exc:
            reaction.limitations.append(f"UniProt unavailable for EC {ec}: {exc}")
            continue
        enzyme = _enzyme_from_uniprot(entry)
        reaction.enzymes.append(enzyme)
        for claim in enzyme.catalytic_claims:
            if claim.ec_number and claim.ec_number != ec:
                continue
            for provenance in claim.provenance:
                reaction.physiological_claims.append(
                    EvidenceClaim(
                        claim=provenance.claim,
                        status=claim.status,
                        provenance=[provenance],
                        note=(
                            f"protein-specific claim from {enzyme.accession}; "
                            "not a property of the whole pathway"
                        ),
                    )
                )
    directions = {
        claim.physiological_direction
        for enzyme in reaction.enzymes
        for claim in enzyme.catalytic_claims
        if claim.status
        in (EvidenceStatus.EXPERIMENTALLY_CONFIRMED, EvidenceStatus.DATABASE_CURATED)
        and claim.physiological_direction is not PhysiologicalDirection.UNKNOWN
    }
    if len(directions) == 1:
        reaction.physiological_direction = directions.pop()
        reaction.limitations.append(
            "physiological direction comes from a protein-specific UniProt "
            "claim, not from Rhea equation direction"
        )
    else:
        reaction.limitations.append(
            "physiological direction UNKNOWN: no consistent curated claim"
        )


def enrich_with_rhea(
    reaction: BiochemicalReaction, rhea_adapter: Any, limit: int = 1
) -> None:
    """Attach curated Rhea reaction records referenced by UniProt claims."""

    rhea_ids: List[str] = []
    for enzyme in reaction.enzymes:
        for claim in enzyme.catalytic_claims:
            for identifier in claim.rhea_ids:
                if identifier not in rhea_ids:
                    rhea_ids.append(identifier)
    for identifier in rhea_ids[:limit]:
        try:
            item = rhea_adapter.get_reaction(identifier)
        except Exception as exc:
            reaction.limitations.append(f"Rhea unavailable for {identifier}: {exc}")
            continue
        for provenance in item.get("provenance", []):
            reaction.provenance.append(
                provenance
                if isinstance(provenance, Provenance)
                else Provenance.model_validate(provenance)
            )
        if item.get("equation"):
            reaction.limitations.append(
                f"Rhea {item['accession']} equation: {item['equation']} "
                "(equation notation only)"
            )
        if evidence := rhea_adapter.direction_evidence(identifier):
            reaction.provenance.append(evidence)
            reaction.equation_direction = rhea_adapter.direction(identifier)
