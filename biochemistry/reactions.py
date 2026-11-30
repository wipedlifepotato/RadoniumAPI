"""Reaction parsing and evidence enrichment.

KEGG equations and Rhea LR/RL/BI codes describe reaction equations.  Only
UniProt physiologicalReactions statements may set a physiological direction,
and the evidence stays attached to that claim.
"""
from __future__ import annotations

import re
from collections import Counter
from fractions import Fraction
from typing import Any, Dict, List, Optional, Tuple

from pydantic import BaseModel, Field, computed_field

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

_COEFFICIENT_RE = re.compile(
    r"^(?:(?P<coefficient>n|\d+(?:\.\d+)?|\d+/\d+)\s+)?"
    r"(?P<compound>C\d+|[A-Za-z][A-Za-z_]*)$"
)


class EquationItem(BaseModel):
    """One parsed equation token with exact coefficient when available."""

    compound_id: str
    raw_token: str
    coefficient: Optional[str] = None
    coefficient_float: Optional[float] = None
    coefficient_unknown: bool = False


class EquationParseResult(BaseModel):
    """Lossless diagnostic result for one curated equation string."""

    equation: str
    direction: EquationDirection
    substrates: List[EquationItem] = Field(default_factory=list)
    products: List[EquationItem] = Field(default_factory=list)
    warnings: List[str] = Field(default_factory=list)
    errors: List[str] = Field(default_factory=list)
    unknown_coefficients: List[str] = Field(default_factory=list)
    complete: bool = True

    @computed_field
    @property
    def usable_for_stoichiometry(self) -> bool:
        return self.complete and not self.errors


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


def _parse_coefficient(raw: Optional[str]) -> Tuple[Optional[Fraction], bool, str]:
    """Return (value, unknown, message). Unknown coefficients never become 1."""

    if raw is None:
        return Fraction(1), False, ""
    if raw.strip().lower() == "n":
        return None, True, f"unknown stoichiometric coefficient 'n' in token '{raw}'"
    try:
        return Fraction(raw), False, ""
    except (ValueError, ZeroDivisionError):
        return None, False, f"unsupported coefficient '{raw}'"


def parse_equation_detailed(equation: str) -> EquationParseResult:
    """Parse an equation without silently discarding or simplifying tokens."""

    direction = equation_direction(equation)
    if "<=>" in equation:
        left, right = equation.split("<=>", 1)
    elif "=>" in equation:
        left, right = equation.split("=>", 1)
    elif "<=" in equation:
        left, right = equation.split("<=", 1)
    else:
        return EquationParseResult(
            equation=equation,
            direction=direction,
            errors=[f"unsupported equation separator: {equation}"],
            complete=False,
        )

    warnings: List[str] = []
    errors: List[str] = []
    unknown_coefficients: List[str] = []

    def side(part: str) -> List[EquationItem]:
        items: List[EquationItem] = []
        for raw_token in part.split("+"):
            token = raw_token.strip()
            if not token:
                errors.append(f"empty equation token in '{equation}'")
                continue
            match = _COEFFICIENT_RE.match(token)
            if not match:
                errors.append(f"unsupported equation token '{token}'")
                continue
            raw_coefficient = match.group("coefficient")
            compound_id = match.group("compound")
            value, unknown, message = _parse_coefficient(raw_coefficient)
            if unknown:
                unknown_coefficients.append(compound_id)
                warnings.append(message)
            elif value is None:
                errors.append(message)
            items.append(
                EquationItem(
                    compound_id=compound_id,
                    raw_token=token,
                    coefficient=str(value) if value is not None else None,
                    coefficient_float=float(value) if value is not None else None,
                    coefficient_unknown=unknown,
                )
            )
        return items

    substrates = side(left)
    products = side(right)
    if not substrates or not products:
        errors.append("equation is missing at least one substrate or product")
    return EquationParseResult(
        equation=equation,
        direction=direction,
        substrates=substrates,
        products=products,
        warnings=warnings,
        errors=errors,
        unknown_coefficients=unknown_coefficients,
        complete=not errors and not unknown_coefficients,
    )


def parse_equation(
    equation: str, compound_names: Optional[Dict[str, str]] = None
) -> Tuple[List[StoichiometricItem], List[StoichiometricItem]]:
    """Backward-compatible wrapper; raises instead of simplifying bad input."""

    result = parse_equation_detailed(equation)
    if not result.complete:
        raise ValueError(
            "; ".join(result.errors + result.warnings)
            or "incomplete biochemical equation"
        )

    def convert(items: List[EquationItem], role: CompoundRole) -> List[StoichiometricItem]:
        return [
            StoichiometricItem(
                compound_id=item.compound_id,
                name=(compound_names or {}).get(item.compound_id),
                coefficient=item.coefficient_float or 1.0,
                role=role,
                source=SourceName.KEGG,
            )
            for item in items
        ]

    return (
        convert(result.substrates, CompoundRole.SUBSTRATE),
        convert(result.products, CompoundRole.PRODUCT),
    )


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
    parsed = parse_equation_detailed(equation) if equation else None
    limitations = [
        "KEGG equation arrows are equation notation, not measured flux",
        "physiological direction is stored on individual UniProt claims, "
        "never inferred for the whole reaction",
    ]
    if parsed is not None:
        limitations.extend(parsed.warnings)
        limitations.extend(parsed.errors)
    return BiochemicalReaction(
        id=record.get("id", ""),
        source=SourceName.KEGG,
        name=record.get("name", ""),
        equation=equation,
        definition=record.get("definition"),
        equation_complete=parsed.complete if parsed else False,
        equation_warnings=parsed.warnings if parsed else [],
        equation_errors=parsed.errors if parsed else ["missing equation"],
        unknown_coefficients=parsed.unknown_coefficients if parsed else [],
        substrates=(
            [
                StoichiometricItem(
                    compound_id=item.compound_id,
                    name=(compound_names or {}).get(item.compound_id),
                    coefficient=item.coefficient_float or 1.0,
                    role=CompoundRole.SUBSTRATE,
                    source=SourceName.KEGG,
                )
                for item in parsed.substrates
                if item.coefficient_float is not None
            ]
            if parsed
            else []
        ),
        products=(
            [
                StoichiometricItem(
                    compound_id=item.compound_id,
                    name=(compound_names or {}).get(item.compound_id),
                    coefficient=item.coefficient_float or 1.0,
                    role=CompoundRole.PRODUCT,
                    source=SourceName.KEGG,
                )
                for item in parsed.products
                if item.coefficient_float is not None
            ]
            if parsed
            else []
        ),
        ec_numbers=record.get("ec_numbers", []),
        equation_direction=equation_direction(equation),
        provenance=_as_provenance(record.get("provenance", [])),
        limitations=limitations,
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
        reviewed=bool(entry.get("reviewed", False)),
        catalytic_claims=claims,
        limitations=entry.get("limitations", []),
    )


def enrich_with_uniprot(
    reaction: BiochemicalReaction, uniprot_adapter: Any, limit: int = 2
) -> None:
    """Attach protein-specific catalytic claims; never choose a protein."""

    for ec in reaction.ec_numbers[:limit]:
        try:
            hits = uniprot_adapter.search_by_ec(ec, limit=3)
            for hit in hits:
                try:
                    entry = uniprot_adapter.get(hit["accession"])
                except Exception as exc:
                    reaction.limitations.append(
                        f"UniProt entry {hit.get('accession')} unavailable: {exc}"
                    )
                    continue
                enzyme = _enzyme_from_uniprot(entry)
                if any(item.accession == enzyme.accession for item in reaction.enzymes):
                    continue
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
                                    f"protein-specific claim from {enzyme.accession} "
                                    f"({enzyme.organism}); not a property of the "
                                    "whole reaction or pathway"
                                ),
                            )
                        )
        except Exception as exc:
            reaction.limitations.append(f"UniProt unavailable for EC {ec}: {exc}")
            continue

    # Reaction-level physiological direction is deliberately never inferred.
    # It stays UNKNOWN until an organism/context is selected and a specific
    # claim is explicitly promoted by a future stage.
    reaction.physiological_direction = PhysiologicalDirection.UNKNOWN
    reaction.limitations.append(
        "reaction-level physiological direction is UNKNOWN; UniProt direction "
        "is retained only on individual protein-specific claims"
    )


def compare_kegg_rhea(
    reaction: BiochemicalReaction,
    rhea_adapter: Any,
    rhea_id: str,
    kegg_adapter: Any = None,
) -> Dict[str, Any]:
    """Compare curated participants without treating EC equality as identity."""

    result: Dict[str, Any] = {
        "rhea_id": rhea_id,
        "status": "INSUFFICIENT_DATA",
        "kegg_participants": [],
        "rhea_participants": [],
        "shared_chebi_ids": [],
        "coefficient_conflicts": [],
        "formula_conflicts": [],
        "protonation_differences": [],
        "direction": {
            "kegg": reaction.equation_direction.value,
            "rhea": rhea_adapter.direction(rhea_id).value,
        },
        "method": "ChEBI DBLINKS mapping + curated formula/charge comparison",
        "limitations": [
            "EC equality alone is not used as evidence of reaction identity"
        ],
    }
    try:
        rhea_participants = rhea_adapter.participants(rhea_id)
    except Exception as exc:
        result["limitations"].append(f"Rhea participants unavailable: {exc}")
        return result
    result["rhea_participants"] = rhea_participants

    if kegg_adapter is None:
        result["limitations"].append(
            "KEGG adapter not supplied; participant identifiers cannot be mapped"
        )
        return result

    kegg_participants = []
    for item in reaction.substrates + reaction.products:
        try:
            record = kegg_adapter.get_compound(item.compound_id)
        except Exception as exc:
            result["limitations"].append(
                f"KEGG compound {item.compound_id} unavailable: {exc}"
            )
            continue
        kegg_participants.append(
            {
                "compound_id": item.compound_id,
                "chebi_ids": record.get("chebi_ids", []),
                "formula": record.get("formula"),
                "coefficient": item.coefficient,
                "role": item.role.value,
            }
        )
    result["kegg_participants"] = kegg_participants

    kegg_by_chebi: Dict[str, List[Dict[str, Any]]] = {}
    for item in kegg_participants:
        for identifier in item["chebi_ids"]:
            kegg_by_chebi.setdefault(identifier, []).append(item)
    rhea_by_chebi: Dict[str, List[Dict[str, Any]]] = {}
    for item in rhea_participants:
        if item.get("accession"):
            rhea_by_chebi.setdefault(item["accession"], []).append(item)
    shared = sorted(set(kegg_by_chebi) & set(rhea_by_chebi))
    result["shared_chebi_ids"] = shared
    if not shared:
        result["limitations"].append(
            "no shared ChEBI identifier; participant correspondence remains unknown"
        )
        return result

    for identifier in shared:
        for kegg_item in kegg_by_chebi[identifier]:
            for rhea_item in rhea_by_chebi[identifier]:
                if kegg_item["coefficient"] != rhea_item["coefficient"]:
                    result["coefficient_conflicts"].append(
                        {
                            "chebi_id": identifier,
                            "kegg": kegg_item["coefficient"],
                            "rhea": rhea_item["coefficient"],
                        }
                    )
                k_formula = kegg_item["formula"]
                r_formula = rhea_item["formula"]
                if k_formula and r_formula and k_formula != r_formula:
                    if (
                        re.sub(r"H\d*", "H", k_formula) == re.sub(r"H\d*", "H", r_formula)
                        and kegg_item["role"] == rhea_item["role"]
                    ):
                        result["protonation_differences"].append(
                            {
                                "chebi_id": identifier,
                                "kegg": k_formula,
                                "rhea": r_formula,
                            }
                        )
                    else:
                        result["formula_conflicts"].append(
                            {
                                "chebi_id": identifier,
                                "kegg": k_formula,
                                "rhea": r_formula,
                            }
                        )

    if result["formula_conflicts"] or result["coefficient_conflicts"]:
        result["status"] = "CONFLICT"
    elif (
        len(shared) == len(kegg_by_chebi) == len(rhea_by_chebi)
        and not result["protonation_differences"]
    ):
        result["status"] = "MATCH"
    else:
        result["status"] = "PARTIAL_MATCH"
    return result


def enrich_with_rhea(
    reaction: BiochemicalReaction,
    rhea_adapter: Any,
    limit: int = 1,
    kegg_adapter: Any = None,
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
        comparison = compare_kegg_rhea(
            reaction, rhea_adapter, identifier, kegg_adapter
        )
        reaction.comparisons.append(comparison)
        reaction.limitations.append(
            f"KEGG/Rhea comparison for {identifier}: {comparison['status']}"
        )
