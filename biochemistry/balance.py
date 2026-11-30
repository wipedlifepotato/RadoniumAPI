"""Local, non-predictive stoichiometric verification.

Rules:
* never add H2O, H+, ATP, ADP, NADH, NADPH, phosphate or CoA;
* never correct an equation;
* never resolve conflicting source values silently;
* formula and charge are independent assertions;
* incomplete equations and unknown coefficients cannot be BALANCED;
* absent data is INSUFFICIENT_DATA, not proof of imbalance.
"""
from __future__ import annotations

import re
from collections import Counter
from enum import Enum
from fractions import Fraction
from typing import Any, Dict, Iterable, List, Optional, Tuple

from pydantic import BaseModel, Field

from .models import CompoundRole, Provenance, SourceName, utcnow
from .reactions import parse_equation_detailed

_ELEMENT_TOKEN = re.compile(r"(?P<symbol>[A-Z][a-z]?)(?P<count>\d+)?")
_FORMULA_ALLOWED = re.compile(r"^[A-Za-z0-9()]+$")


class BalanceStatus(str, Enum):
    BALANCED = "BALANCED"
    UNBALANCED = "UNBALANCED"
    INSUFFICIENT_DATA = "INSUFFICIENT_DATA"
    NOT_APPLICABLE = "NOT_APPLICABLE"


class FormulaValue(BaseModel):
    value: Optional[str] = None
    elements: Dict[str, str] = Field(default_factory=dict)
    provenance: List[Provenance] = Field(default_factory=list)
    conflicts: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)

    @property
    def available(self) -> bool:
        return self.value is not None and not self.conflicts


class ChargeValue(BaseModel):
    value: Optional[int] = None
    provenance: List[Provenance] = Field(default_factory=list)
    conflicts: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)

    @property
    def available(self) -> bool:
        return self.value is not None and not self.conflicts


class BalanceParticipant(BaseModel):
    compound_id: str
    role: CompoundRole
    coefficient: Optional[str]
    coefficient_float: Optional[float] = None
    formula: FormulaValue
    charge: ChargeValue
    element_contributions: Dict[str, str] = Field(default_factory=dict)
    charge_contribution: Optional[int] = None
    limitations: List[str] = Field(default_factory=list)


class BalanceReport(BaseModel):
    reaction_id: str
    source: SourceName
    equation: str
    equation_complete: bool
    usable_for_stoichiometry: bool
    element_balance: Dict[str, str] = Field(default_factory=dict)
    charge_balance: Optional[int] = None
    element_status: BalanceStatus = BalanceStatus.INSUFFICIENT_DATA
    charge_status: BalanceStatus = BalanceStatus.INSUFFICIENT_DATA
    status: BalanceStatus = BalanceStatus.INSUFFICIENT_DATA
    participants: List[BalanceParticipant] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


def balance_status(
    element_status: BalanceStatus, charge_status: BalanceStatus
) -> BalanceStatus:
    statuses = {element_status, charge_status}
    if BalanceStatus.UNBALANCED in statuses:
        return BalanceStatus.UNBALANCED
    if BalanceStatus.INSUFFICIENT_DATA in statuses:
        return BalanceStatus.INSUFFICIENT_DATA
    if statuses == {BalanceStatus.NOT_APPLICABLE}:
        return BalanceStatus.NOT_APPLICABLE
    if statuses == {BalanceStatus.BALANCED}:
        return BalanceStatus.BALANCED
    return BalanceStatus.INSUFFICIENT_DATA


def parse_formula(formula: Optional[str]) -> Dict[str, Fraction]:
    """Parse a simple molecular formula into exact element counts.

    Parentheses are supported; isotopes, charge suffixes, dots and decimal
    counts are rejected instead of being guessed.
    """

    if not formula:
        raise ValueError("missing formula")
    text = formula.strip()
    if not text or not _FORMULA_ALLOWED.match(text):
        raise ValueError(f"unsupported formula format: {formula}")
    if any(char.isdigit() for char in text) and "." in text:
        raise ValueError(f"unsupported formula format: {formula}")

    def parse_group(start: int, end: int) -> Dict[str, Fraction]:
        result: Counter[str] = Counter()
        position = start
        while position < end:
            char = text[position]
            if char == "(":
                depth = 1
                close = position + 1
                while close < end and depth:
                    if text[close] == "(":
                        depth += 1
                    elif text[close] == ")":
                        depth -= 1
                    close += 1
                if depth:
                    raise ValueError(f"unmatched parenthesis in {formula}")
                multiplier_text = ""
                while close < end and text[close].isdigit():
                    multiplier_text += text[close]
                    close += 1
                multiplier = Fraction(int(multiplier_text)) if multiplier_text else Fraction(1)
                nested_end = close - len(multiplier_text) - 1
                nested = parse_group(position + 1, nested_end)
                for symbol, count in nested.items():
                    result[symbol] += count * multiplier
                position = close
                continue
            if char == ")":
                raise ValueError(f"unmatched parenthesis in {formula}")
            match = _ELEMENT_TOKEN.match(text, position)
            if not match or match.end() > end:
                raise ValueError(f"unsupported formula format: {formula}")
            symbol = match.group("symbol")
            raw_count = match.group("count")
            result[symbol] += Fraction(int(raw_count)) if raw_count else Fraction(1)
            position = match.end()
        return dict(result)

    elements = parse_group(0, len(text))
    if not elements:
        raise ValueError(f"unsupported formula format: {formula}")
    return elements


def _provenance(
    source: SourceName,
    record_id: str,
    url: str,
    field: str,
    claim: str,
    method: str,
    retrieved_at: Any = None,
    limitations: Optional[List[str]] = None,
) -> Provenance:
    return Provenance(
        source=source,
        record_id=record_id,
        url=url,
        field=field,
        claim=claim,
        method=method,
        retrieved_at=retrieved_at or utcnow(),
        limitations=limitations or [],
    )


def _as_provenance(item: Any) -> Provenance:
    return item if isinstance(item, Provenance) else Provenance.model_validate(item)


def _chebi_ids(kegg_record: Dict[str, Any]) -> List[str]:
    return list(kegg_record.get("chebi_ids", []))


def compound_formula(
    compound_id: str,
    adapters: Dict[str, Any],
    rhea_participant: Optional[Dict[str, Any]] = None,
) -> FormulaValue:
    """Resolve one formula from explicit curated sources only."""

    result = FormulaValue()
    raw_values: List[Tuple[str, Provenance, Dict[str, Any]]] = []
    kegg = adapters.get("KEGG")
    chebi = adapters.get("ChEBI")

    if rhea_participant and rhea_participant.get("formula"):
        raw = rhea_participant["formula"]
        raw_values.append(
            (
                raw,
                _provenance(
                    SourceName.RHEA,
                    rhea_participant.get("accession") or compound_id,
                    rhea_participant.get("url", ""),
                    "sparql:formula",
                    f"{compound_id} formula {raw}",
                    "Rhea SPARQL participant formula",
                    rhea_participant.get("_retrieved_at"),
                    rhea_participant.get("_limitations", []),
                ),
                rhea_participant,
            )
        )

    if kegg is not None:
        try:
            record = kegg.get_compound(compound_id)
            formula = record.get("formula")
            if formula:
                prov = _provenance(
                    SourceName.KEGG,
                    record.get("id", compound_id),
                    record.get("url", ""),
                    "FORMULA",
                    f"{compound_id} formula {formula}",
                    "KEGG REST flat-file FORMULA",
                    record.get("_retrieved_at"),
                    (["served from stale cache"] if record.get("_stale") else []),
                )
                raw_values.append((formula, prov, record))
                for item in record.get("provenance", []):
                    result.provenance.append(_as_provenance(item))
            else:
                result.limitations.append(f"KEGG has no FORMULA for {compound_id}")
            for identifier in _chebi_ids(record):
                if chebi is None:
                    continue
                try:
                    chebi_record = chebi.get_compound(identifier)
                except Exception as exc:
                    result.limitations.append(
                        f"ChEBI {identifier} unavailable for formula: {exc}"
                    )
                    continue
                chebi_formula = chebi_record.get("formula")
                if chebi_formula:
                    prov = _provenance(
                        SourceName.CHEBI,
                        chebi_record.get("chebi_accession", identifier),
                        chebi_record.get("url", ""),
                        "chemical_data.formula",
                        f"{identifier} formula {chebi_formula}",
                        "ChEBI public API compound formula",
                        chebi_record.get("_retrieved_at"),
                        (["served from stale cache"] if chebi_record.get("_stale") else []),
                    )
                    raw_values.append((chebi_formula, prov, chebi_record))
        except Exception as exc:
            result.limitations.append(f"KEGG compound {compound_id} unavailable: {exc}")
    else:
        result.limitations.append("KEGG adapter unavailable; formula may be incomplete")

    for _, prov, _ in raw_values:
        if prov not in result.provenance:
            result.provenance.append(prov)

    distinct = {value for value, _, _ in raw_values}
    if not distinct:
        result.limitations.append(f"no formula found for {compound_id}")
        return result
    if len(distinct) > 1:
        result.conflicts = [
            {
                "values": sorted(distinct),
                "sources": [item[1].source.value for item in raw_values],
            }
        ]
        result.limitations.append(
            "conflicting formulas from curated sources; no value is selected"
        )
        return result

    chosen = sorted(distinct)[0]
    try:
        result.elements = {
            element: str(count) for element, count in parse_formula(chosen).items()
        }
    except ValueError as exc:
        result.limitations.append(str(exc))
        return result
    result.value = chosen
    return result


def compound_charge(
    compound_id: str,
    adapters: Dict[str, Any],
    rhea_participant: Optional[Dict[str, Any]] = None,
    kegg_record: Optional[Dict[str, Any]] = None,
) -> ChargeValue:
    """Resolve one formal charge from sources that actually curate it."""

    result = ChargeValue()
    raw_values: List[Tuple[int, Provenance]] = []
    chebi = adapters.get("ChEBI")

    if rhea_participant and rhea_participant.get("charge") is not None:
        raw = int(rhea_participant["charge"])
        raw_values.append(
            (
                raw,
                _provenance(
                    SourceName.RHEA,
                    rhea_participant.get("accession") or compound_id,
                    rhea_participant.get("url", ""),
                    "sparql:charge",
                    f"{compound_id} formal charge {raw}",
                    "Rhea SPARQL participant charge",
                    rhea_participant.get("_retrieved_at"),
                    rhea_participant.get("_limitations", []),
                ),
            )
        )

    identifiers: List[str] = []
    if kegg_record is None and adapters.get("KEGG") is not None:
        try:
            kegg_record = adapters["KEGG"].get_compound(compound_id)
        except Exception as exc:
            result.limitations.append(f"KEGG compound {compound_id} unavailable: {exc}")
    if kegg_record is not None:
        identifiers = _chebi_ids(kegg_record)
        if not identifiers:
            result.limitations.append(
                f"KEGG has no charge field and no ChEBI DBLINK for {compound_id}"
            )
    if compound_id.startswith("CHEBI:"):
        identifiers.append(compound_id)

    for identifier in dict.fromkeys(identifiers):
        if chebi is None:
            result.limitations.append("ChEBI adapter unavailable; charge cannot be checked")
            continue
        try:
            record = chebi.get_compound(identifier)
        except Exception as exc:
            result.limitations.append(f"ChEBI {identifier} unavailable for charge: {exc}")
            continue
        value = record.get("charge")
        if value is None:
            result.limitations.append(f"ChEBI has no charge for {identifier}")
            continue
        prov = _provenance(
            SourceName.CHEBI,
            record.get("chebi_accession", identifier),
            record.get("url", ""),
            "chemical_data.charge",
            f"{identifier} formal charge {value}",
            "ChEBI public API compound charge",
            record.get("_retrieved_at"),
            (["served from stale cache"] if record.get("_stale") else []),
        )
        raw_values.append((int(value), prov))

    for _, prov in raw_values:
        if prov not in result.provenance:
            result.provenance.append(prov)

    distinct = {value for value, _ in raw_values}
    if not distinct:
        result.limitations.append(f"no curated charge found for {compound_id}")
        return result
    if len(distinct) > 1:
        result.conflicts = [
            {
                "values": sorted(distinct),
                "sources": [item[1].source.value for item in raw_values],
            }
        ]
        result.limitations.append(
            "conflicting charges from curated sources; no value is selected"
        )
        return result
    result.value = sorted(distinct)[0]
    return result


def _empty_report(reaction_id: str, source: SourceName, equation: str) -> BalanceReport:
    return BalanceReport(
        reaction_id=reaction_id,
        source=source,
        equation=equation,
        equation_complete=False,
        usable_for_stoichiometry=False,
        element_status=BalanceStatus.NOT_APPLICABLE,
        charge_status=BalanceStatus.NOT_APPLICABLE,
        status=BalanceStatus.NOT_APPLICABLE,
        limitations=["reaction cannot be evaluated with curated data"],
    )


def _kegg_reaction(reaction_id: str, adapters: Dict[str, Any]) -> Optional[BalanceReport]:
    kegg = adapters.get("KEGG")
    if kegg is None:
        return None
    try:
        record = kegg.get_reaction(reaction_id)
    except Exception:
        return None
    equation = record.get("equation", "")
    parsed = parse_equation_detailed(equation)
    report = BalanceReport(
        reaction_id=reaction_id,
        source=SourceName.KEGG,
        equation=equation,
        equation_complete=parsed.complete,
        usable_for_stoichiometry=parsed.usable_for_stoichiometry,
        limitations=parsed.errors + parsed.warnings,
    )
    for prov in record.get("provenance", []):
        report.provenance.append(_as_provenance(prov))
    return report


def _rhea_reaction(reaction_id: str, adapters: Dict[str, Any]) -> Optional[BalanceReport]:
    rhea = adapters.get("Rhea")
    if rhea is None:
        return None
    try:
        record = rhea.get_reaction(reaction_id)
        participants_raw = rhea.participants(reaction_id)
    except Exception:
        return None
    equation = record.get("equation", "")
    issues: List[str] = []
    if not participants_raw:
        issues.append("Rhea participant list is empty")
    for raw in participants_raw:
        if raw.get("role") not in ("substrate", "product"):
            issues.append(
                f"Rhea participant {raw.get('accession') or raw.get('rhea_id')} "
                "has no curated side"
            )
        if raw.get("coefficient") is None:
            issues.append(
                f"Rhea participant {raw.get('accession') or raw.get('rhea_id')} "
                "has no curated coefficient"
            )
    report = BalanceReport(
        reaction_id=reaction_id,
        source=SourceName.RHEA,
        equation=equation,
        equation_complete=bool(participants_raw) and not issues,
        usable_for_stoichiometry=bool(participants_raw) and not issues,
        limitations=issues,
    )
    for prov in record.get("provenance", []):
        report.provenance.append(_as_provenance(prov))
    return report


def _balance(
    participants: Iterable[BalanceParticipant],
) -> Tuple[Dict[str, Fraction], Fraction, bool]:
    elements: Counter[str] = Counter()
    charge = Fraction(0)
    charge_exact = True
    for participant in participants:
        if participant.coefficient_float is None:
            continue
        coefficient = Fraction(participant.coefficient or "1")
        sign = 1 if participant.role is CompoundRole.PRODUCT else -1
        if participant.role is CompoundRole.UNKNOWN:
            continue
        for element, raw_count in participant.formula.elements.items():
            contribution = sign * coefficient * Fraction(raw_count)
            elements[element] += contribution
            participant.element_contributions[element] = str(contribution)
        if participant.charge.value is not None:
            product = sign * coefficient * participant.charge.value
            charge += product
            if product.denominator == 1:
                participant.charge_contribution = int(product)
            else:
                charge_exact = False
    return dict(elements), charge, charge_exact


def balance_reaction(reaction_id: str, adapters: Dict[str, Any]) -> BalanceReport:
    """Verify one curated reaction locally, without changing its equation."""

    identifier = reaction_id.strip()
    if identifier.upper().startswith("RHEA:") or (
        identifier.isdigit() and adapters.get("Rhea") is not None
    ):
        report = _rhea_reaction(identifier, adapters)
        rhea_participants = (
            adapters["Rhea"].participants(identifier) if report else []
        )
    else:
        report = _kegg_reaction(identifier, adapters)
        rhea_participants = []

    if report is None:
        return _empty_report(identifier, SourceName.KEGG, "")

    participants: List[BalanceParticipant] = []
    if report.source is SourceName.RHEA:
        for raw in rhea_participants:
            compound_id = raw.get("accession") or raw.get("rhea_id", "")
            formula = compound_formula(compound_id, adapters, raw)
            charge = compound_charge(compound_id, adapters, raw)
            raw_coefficient = raw.get("coefficient")
            raw_role = raw.get("role")
            role = (
                CompoundRole.PRODUCT
                if raw_role == "product"
                else CompoundRole.SUBSTRATE
                if raw_role == "substrate"
                else CompoundRole.UNKNOWN
            )
            coefficient = (
                str(raw_coefficient) if raw_coefficient is not None else None
            )
            coefficient_float = (
                float(raw_coefficient) if raw_coefficient is not None else None
            )
            participant_limitations = []
            if not compound_id:
                participant_limitations.append("missing curated compound identifier")
            if role is CompoundRole.UNKNOWN:
                participant_limitations.append("missing curated reaction side")
            if coefficient is None:
                participant_limitations.append("missing curated coefficient")
            participants.append(
                BalanceParticipant(
                    compound_id=compound_id,
                    role=role,
                    coefficient=coefficient,
                    coefficient_float=coefficient_float,
                    formula=formula,
                    charge=charge,
                    limitations=participant_limitations,
                )
            )
    else:
        parsed = parse_equation_detailed(report.equation)
        for role, items in (
            (CompoundRole.SUBSTRATE, parsed.substrates),
            (CompoundRole.PRODUCT, parsed.products),
        ):
            for item in items:
                formula = compound_formula(item.compound_id, adapters)
                charge = compound_charge(item.compound_id, adapters)
                participants.append(
                    BalanceParticipant(
                        compound_id=item.compound_id,
                        role=role,
                        coefficient=item.coefficient,
                        coefficient_float=item.coefficient_float,
                        formula=formula,
                        charge=charge,
                    )
                )
        for unknown in parsed.unknown_coefficients:
            report.limitations.append(
                f"unknown coefficient for {unknown}; it is excluded from sums "
                "and prevents a BALANCED result"
            )

    report.participants = participants
    for participant in participants:
        report.provenance.extend(participant.formula.provenance)
        report.provenance.extend(participant.charge.provenance)
        report.limitations.extend(
            f"{participant.compound_id}: {item}"
            for item in (
                participant.limitations
                + participant.formula.limitations
                + participant.charge.limitations
            )
        )

    if not participants or not report.usable_for_stoichiometry:
        report.element_status = BalanceStatus.INSUFFICIENT_DATA
        report.charge_status = BalanceStatus.INSUFFICIENT_DATA
        report.status = BalanceStatus.INSUFFICIENT_DATA
        if "topological" not in report.limitations:
            report.limitations.append(
                "equation is incomplete; stoichiometry is not evaluated"
            )
        return report

    missing_formula = any(not item.formula.available for item in participants)
    missing_charge = any(item.charge.value is None for item in participants)

    elements, charge, charge_exact = _balance(participants)
    report.element_balance = {
        element: str(count) for element, count in sorted(elements.items())
    }
    if charge.denominator == 1:
        report.charge_balance = int(charge)
    else:
        report.limitations.append(
            "fractional charge contribution is not rounded to an integer"
        )
    if missing_charge or not charge_exact:
        report.charge_status = BalanceStatus.INSUFFICIENT_DATA

    if missing_formula:
        report.element_status = BalanceStatus.INSUFFICIENT_DATA

    if not missing_formula:
        report.element_status = (
            BalanceStatus.BALANCED
            if all(value == 0 for value in elements.values())
            else BalanceStatus.UNBALANCED
        )
    if not missing_charge and charge_exact:
        report.charge_status = (
            BalanceStatus.BALANCED if charge == 0 else BalanceStatus.UNBALANCED
        )
    report.status = balance_status(report.element_status, report.charge_status)
    return report
