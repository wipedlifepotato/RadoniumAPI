"""Stage 3.1: local stoichiometric verification, fully offline."""
from __future__ import annotations

from datetime import datetime, timezone

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry.balance import (
    BalanceStatus,
    balance_reaction,
    balance_status,
    compound_charge,
    compound_formula,
    parse_formula,
)
from biochemistry.router import router, set_adapters


class FakeKEGG:
    def __init__(self, equations=None, compounds=None):
        self.equations = equations or {}
        self.compounds = compounds or {}

    def get_reaction(self, reaction_id):
        if reaction_id not in self.equations:
            raise RuntimeError("unknown KEGG reaction")
        return {
            "equation": self.equations[reaction_id],
            "provenance": [
                {
                    "source": "KEGG",
                    "record_id": reaction_id,
                    "url": f"https://www.kegg.jp/entry/{reaction_id}",
                    "field": "EQUATION",
                    "claim": self.equations[reaction_id],
                    "method": "fake KEGG adapter",
                    "retrieved_at": datetime.now(timezone.utc).isoformat(),
                }
            ],
        }

    def get_compound(self, compound_id):
        if compound_id not in self.compounds:
            raise RuntimeError(f"unknown KEGG compound {compound_id}")
        return {
            "id": compound_id,
            "formula": self.compounds[compound_id][0],
            "chebi_ids": self.compounds[compound_id][1],
            "url": f"https://www.kegg.jp/entry/{compound_id}",
            "provenance": [],
        }


class FakeChEBI:
    def __init__(self, records=None):
        self.records = records or {}

    def get_compound(self, identifier):
        if identifier not in self.records:
            raise RuntimeError(f"unknown ChEBI compound {identifier}")
        formula, charge = self.records[identifier]
        return {
            "chebi_accession": identifier,
            "formula": formula,
            "charge": charge,
            "url": f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={identifier}",
            "provenance": [],
        }


class FakeRhea:
    def __init__(self, record=None, participants=None):
        self.record = record or {"equation": "A = B", "provenance": []}
        self.participants_data = participants or []

    def get_reaction(self, reaction_id):
        return self.record

    def participants(self, reaction_id):
        return self.participants_data

    def direction(self, reaction_id):
        from biochemistry.models import EquationDirection

        return EquationDirection.BIDIRECTIONAL


def _adapters(equations=None, compounds=None, chebi=None, rhea=None):
    return {
        "KEGG": FakeKEGG(equations, compounds),
        "ChEBI": FakeChEBI(chebi),
        "Rhea": rhea or FakeRhea(),
    }


def test_formula_parser_supports_groups_and_rejects_junk():
    assert parse_formula("C6H12O6") == {
        "C": __import__("fractions").Fraction(6),
        "H": __import__("fractions").Fraction(12),
        "O": __import__("fractions").Fraction(6),
    }
    assert parse_formula("Ca(OH)2")["O"] == 2
    for bad in ("C6H12O6+", "13C6H12O6", "C1.5H3", "C6H12O6.Na"):
        with pytest.raises(ValueError):
            parse_formula(bad)


def test_real_kegg_isomerisation_is_element_balanced(biochem_offline_sources):
    report = balance_reaction("R00307", biochem_offline_sources)
    assert report.element_status is BalanceStatus.BALANCED
    assert report.status is BalanceStatus.INSUFFICIENT_DATA
    assert report.charge_status is BalanceStatus.INSUFFICIENT_DATA
    assert report.element_balance == {"C": "0", "H": "0", "O": "0"}


def test_real_rhea_isomerisation_is_balanced(biochem_offline_sources):
    report = balance_reaction("RHEA:28549", biochem_offline_sources)
    assert report.element_status is BalanceStatus.BALANCED
    assert report.charge_status is BalanceStatus.BALANCED
    assert report.status is BalanceStatus.BALANCED
    assert report.equation == "alpha-D-glucose <=> alpha-D-fructose"
    assert any(item.source.value == "Rhea" for item in report.provenance)


def test_truly_unbalanced_reaction_is_detected():
    adapters = _adapters(
        equations={"R00001": "A + B => C"},
        compounds={
            "A": ("H2", ["CHEBI:1"]),
            "B": ("O", ["CHEBI:2"]),
            "C": ("H2O2", ["CHEBI:3"]),
        },
        chebi={
            "CHEBI:1": ("H2", 0),
            "CHEBI:2": ("O", 0),
            "CHEBI:3": ("H2O2", 0),
        },
    )
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.UNBALANCED
    assert report.charge_status is BalanceStatus.BALANCED
    assert report.status is BalanceStatus.UNBALANCED
    assert report.element_balance["O"] == "1"


def test_element_balanced_charge_unbalanced_is_reported():
    adapters = _adapters(
        equations={"R00001": "A => B"},
        compounds={
            "A": ("H", []),
            "B": ("H", []),
        },
        chebi={"CHEBI:1": ("H", 1), "CHEBI:2": ("H", 0)},
    )
    adapters["KEGG"].compounds["A"] = ("H", ["CHEBI:1"])
    adapters["KEGG"].compounds["B"] = ("H", ["CHEBI:2"])
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.BALANCED
    assert report.charge_status is BalanceStatus.UNBALANCED
    assert report.charge_balance == -1


def test_one_element_imbalance_is_isolated():
    adapters = _adapters(
        equations={"R00001": "A + O => B"},
        compounds={
            "A": ("H2", []),
            "O": ("O", []),
            "B": ("H2", []),
        },
    )
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.UNBALANCED
    assert report.element_balance["O"] == "-1"
    assert report.element_balance["H"] == "0"


def test_fractional_coefficients_are_exact():
    rhea = FakeRhea(
        participants=[
            {
                "accession": "CHEBI:1",
                "rhea_id": "1",
                "name": "A",
                "formula": "H2",
                "charge": 0,
                "coefficient": 0.5,
                "role": "substrate",
                "url": "https://www.rhea-db.org/rhea/1",
            },
            {
                "accession": "CHEBI:2",
                "rhea_id": "2",
                "name": "B",
                "formula": "H",
                "charge": 0,
                "coefficient": 1,
                "role": "product",
                "url": "https://www.rhea-db.org/rhea/2",
            },
        ]
    )
    report = balance_reaction("RHEA:99999", {"Rhea": rhea, "ChEBI": FakeChEBI()})
    assert report.element_status is BalanceStatus.BALANCED
    assert report.element_balance == {"H": "0"}


def test_missing_formula_never_becomes_balanced():
    adapters = _adapters(
        equations={"R00001": "A => B"},
        compounds={"A": (None, []), "B": ("H", [])},
    )
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.INSUFFICIENT_DATA
    assert report.status is BalanceStatus.INSUFFICIENT_DATA


def test_missing_charge_never_becomes_balanced():
    adapters = _adapters(
        equations={"R00001": "A => B"},
        compounds={"A": ("H", []), "B": ("H", [])},
    )
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.BALANCED
    assert report.charge_status is BalanceStatus.INSUFFICIENT_DATA
    assert report.status is BalanceStatus.INSUFFICIENT_DATA


def test_formula_conflict_is_not_silently_resolved():
    adapters = _adapters(
        equations={"R00001": "A => B"},
        compounds={"A": ("H2", ["CHEBI:1"]), "B": ("H2", [])},
        chebi={"CHEBI:1": ("O2", 0)},
    )
    report = balance_reaction("R00001", adapters)
    assert report.element_status is BalanceStatus.INSUFFICIENT_DATA
    assert any(not item.formula.conflicts for item in report.participants)
    assert report.participants[0].formula.conflicts
    assert report.participants[0].formula.value is None


def test_unknown_coefficient_prevents_balanced():
    adapters = _adapters(
        equations={"R00001": "n A => B"},
        compounds={"A": ("H", []), "B": ("H", [])},
    )
    report = balance_reaction("R00001", adapters)
    assert report.usable_for_stoichiometry is False
    assert report.status is BalanceStatus.INSUFFICIENT_DATA
    assert report.charge_balance is None


def test_unsupported_formula_is_not_treated_as_missing_data_only():
    adapters = _adapters(
        equations={"R00001": "A => B"},
        compounds={"A": ("C6H12O6+", []), "B": ("C6H12O6", [])},
    )
    report = balance_reaction("R00001", adapters)
    assert report.status is BalanceStatus.INSUFFICIENT_DATA
    assert any("unsupported formula format" in item for item in report.limitations)


def test_unknown_participant_is_not_dropped_from_diagnostics():
    adapters = _adapters(
        equations={"R00001": "A + X999 => B"},
        compounds={"A": ("H", []), "B": ("H", [])},
    )
    report = balance_reaction("R00001", adapters)
    assert report.usable_for_stoichiometry is False
    assert any("unsupported equation token 'X999'" in item for item in report.limitations)


def test_source_unavailability_degrades_gracefully():
    report = balance_reaction("R00001", {"ChEBI": FakeChEBI()})
    assert report.status is BalanceStatus.NOT_APPLICABLE
    report = balance_reaction("RHEA:99999", {})
    assert report.status is BalanceStatus.NOT_APPLICABLE


def test_balance_status_combinations():
    assert balance_status(BalanceStatus.BALANCED, BalanceStatus.BALANCED) is BalanceStatus.BALANCED
    assert balance_status(BalanceStatus.BALANCED, BalanceStatus.UNBALANCED) is BalanceStatus.UNBALANCED
    assert balance_status(BalanceStatus.BALANCED, BalanceStatus.INSUFFICIENT_DATA) is BalanceStatus.INSUFFICIENT_DATA
    assert balance_status(BalanceStatus.NOT_APPLICABLE, BalanceStatus.NOT_APPLICABLE) is BalanceStatus.NOT_APPLICABLE


def test_formula_and_charge_provenance_are_field_level(biochem_offline_sources):
    report = balance_reaction("RHEA:28549", biochem_offline_sources)
    fields = {(item.source.value, item.field) for item in report.provenance}
    assert ("Rhea", "sparql:formula") in fields
    assert ("Rhea", "sparql:charge") in fields
    keys = [(item.source.value, item.field, item.claim) for item in report.provenance]
    assert len(keys) == len(set(keys))


def test_rhea_missing_coefficient_prevents_balanced():
    rhea = FakeRhea(
        participants=[
            {
                "accession": "CHEBI:1",
                "rhea_id": "1",
                "name": "A",
                "formula": "H2",
                "charge": 0,
                "coefficient": None,
                "role": "substrate",
                "url": "https://www.rhea-db.org/rhea/99999",
            }
        ]
    )
    report = balance_reaction("RHEA:99999", {"Rhea": rhea, "ChEBI": FakeChEBI()})
    assert report.usable_for_stoichiometry is False
    assert report.status is BalanceStatus.INSUFFICIENT_DATA
    assert any("missing curated coefficient" in item for item in report.limitations)


def test_api_balance_schema(biochem_offline_sources):
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    set_adapters(biochem_offline_sources)
    with TestClient(app) as client:
        response = client.get("/api/biochemistry/balance/RHEA:28549")
    set_adapters(None)
    assert response.status_code == 200
    payload = response.json()
    for key in (
        "reaction_id", "equation", "element_balance", "charge_balance",
        "element_status", "charge_status", "status", "provenance",
        "limitations", "sources",
    ):
        assert key in payload
    assert payload["status"] == "BALANCED"
