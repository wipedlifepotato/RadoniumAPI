from __future__ import annotations

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient
from rdkit import Chem

import rdkit_router


@pytest.fixture()
def reaction_client():
    app = FastAPI()
    app.include_router(rdkit_router.router)
    return TestClient(app)


def _request(client: TestClient, smiles: str, reaction_smarts: str):
    return client.get(
        "/rdkit/api/reaction",
        params={"smiles": smiles, "reaction_smarts": reaction_smarts},
    )


def test_identity_reaction_keeps_legacy_fields_and_adds_diagnostics(reaction_client):
    response = _request(
        reaction_client, "CCO", "[C:1]-[O:2]>>[C:1]-[O:2]"
    )
    assert response.status_code == 200
    body = response.json()
    assert body["products"] == ["CCO"]
    assert body["product_count"] == 1
    assert body["diagnostics"]["executable"] is True
    assert body["diagnostics"]["outcome_count"] == 1
    assert body["diagnostics"]["successful_product_count"] == 1
    assert body["diagnostics"]["failed_product_count"] == 0
    assert body["diagnostics"]["limit_reached"] is False
    assert body["diagnostics"]["truncation_status"] == "not_reached"


def test_zero_outcomes_keep_legacy_empty_response(reaction_client):
    response = _request(
        reaction_client, "CC", "[N:1]>>[N:1]"
    )
    assert response.status_code == 200
    body = response.json()
    assert body["products"] == []
    assert body["product_count"] == 0
    assert body["message"]
    assert body["diagnostics"]["outcome_count"] == 0


def test_mapped_atom_deletion_and_radical_are_reported_not_judged(reaction_client):
    response = _request(
        reaction_client,
        "CCO",
        "[CH3:1][CH2:2][OH:3]>>[CH3:1][CH2:2]",
    )
    body = response.json()
    product = body["diagnostics"]["outcomes"][0]["products"][0]
    assert product["smiles"] == "[CH2]C"
    assert product["sanitized"] is True
    assert product["stereochemistry"]["input_comparison"] == "not_assessed"
    assert body["diagnostics"]["template_mapping"]["missing_from_products"] == [3]
    assert body["diagnostics"]["template_mapping"]["status"] == (
        "observed_template_mapping_only"
    )
    assert body["diagnostics"]["input_observations"]["element_counts"]["O"] == 1
    assert body["diagnostics"]["outcomes"][0]["observations"][
        "element_delta_from_supplied_reactant"
    ] == {"O": -1}
    assert "radical_atoms" in body["diagnostics"]["outcomes"][0]["products"][0][
        "observations"
    ]
    assert any(
        "do not establish chemical feasibility" in item
        for item in body["diagnostics"]["limitations"]
    )


def test_stereochemistry_retention_inversion_and_loss_are_observed(reaction_client):
    smiles = "F[C@](Cl)(Br)I"
    template = "[C@:1](F)(Cl)(Br)I>>{}"
    cases = [
        ("[C@:1](F)(Cl)(Br)I", True),
        ("[C@@:1](F)(Cl)(Br)I", True),
        ("[C:1](F)(Cl)(Br)I", False),
    ]
    observed = []
    for product_template, assigned in cases:
        body = _request(reaction_client, smiles, template.format(product_template)).json()
        product = body["diagnostics"]["outcomes"][0]["products"][0]
        center = product["stereochemistry"]["mapped_centers"][0]
        assert center["assigned"] is assigned
        assert product["stereochemistry"]["input_comparison"] == "not_assessed"
        observed.append(center["cip"])
    assert observed[0] != observed[1]
    assert observed[2] is None


def test_charge_delta_is_reported_as_an_observation(reaction_client):
    body = _request(reaction_client, "N", "[NH3:1]>>[NH4+:1]").json()
    outcome = body["diagnostics"]["outcomes"][0]
    assert outcome["observations"]["product_formal_charge"] == 1
    assert outcome["observations"]["formal_charge_delta_from_supplied_reactant"] == 1
    assert outcome["observations"]["scope"] == (
        "supplied reactant and returned products only"
    )


def test_radical_electron_counts_are_reported_when_rdkit_observes_them(
    reaction_client,
):
    body = _request(reaction_client, "C", "[C:1]>>[CH2:1]").json()
    product_observations = body["diagnostics"]["outcomes"][0]["products"][0][
        "observations"
    ]
    assert product_observations["radical_atoms"] == [
        {"atom_index": 0, "atom_map": None, "radical_electrons": 2}
    ]
    assert product_observations["mapped_atoms"] == [
        {
            "atom_index": 0,
            "atom_map": 1,
            "element": "C",
            "formal_charge": 0,
        }
    ]


def test_each_outcome_and_each_product_is_accounted_for(reaction_client):
    body = _request(
        reaction_client,
        "CCC",
        "[C:1]-[C:2]>>[C:1].[C:2]",
    ).json()
    diagnostics = body["diagnostics"]
    assert diagnostics["outcome_count"] == 4
    assert len(diagnostics["outcomes"]) == 4
    assert all(outcome["product_count"] == 2 for outcome in diagnostics["outcomes"])
    assert diagnostics["successful_product_count"] == 8
    assert diagnostics["failed_product_count"] == 0
    assert sum(len(outcome["products"]) for outcome in diagnostics["outcomes"]) == 8


def test_max_products_caps_outcomes_and_reports_unknown_truncation(reaction_client):
    response = reaction_client.get(
        "/rdkit/api/reaction",
        params={
            "smiles": "CCC",
            "reaction_smarts": "[C:1]-[C:2]>>[C:1].[C:2]",
            "maxProducts": 2,
        },
    )
    assert response.status_code == 200
    diagnostics = response.json()["diagnostics"]
    assert diagnostics["max_products"] == 2
    assert diagnostics["outcome_count"] == 2
    assert len(diagnostics["outcomes"]) == 2
    assert diagnostics["limit_reached"] is True
    assert diagnostics["truncation_status"] == "unknown"


def test_multiple_reactant_templates_are_rejected_before_execution(reaction_client):
    response = _request(
        reaction_client, "CC", "[C:1].[O:2]>>[C:1]-[O:2]"
    )
    assert response.status_code == 400
    detail = response.json()["detail"]
    assert "requires 2 reactant templates" in detail
    assert "one input molecule" in detail
    assert "ChemicalParserException" not in detail


def test_legacy_products_keep_rdkit_discovery_order(reaction_client):
    body = _request(
        reaction_client, "CCC", "[C:1]-[C:2]>>[C:1].[C:2]"
    ).json()
    assert body["products"] == ["C", "CC"]


def test_product_processing_error_is_reported_without_dropping_other_products(
    reaction_client, monkeypatch
):
    original = rdkit_router.Chem.MolToSmiles
    calls = 0

    def fail_first_product(mol, *args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 1:
            raise RuntimeError("synthetic serialization failure")
        return original(mol, *args, **kwargs)

    monkeypatch.setattr(rdkit_router.Chem, "MolToSmiles", fail_first_product)
    body = _request(
        reaction_client,
        "CCC",
        "[C:1]-[C:2]>>[C:1].[C:2]",
    ).json()
    diagnostics = body["diagnostics"]
    products = [
        product
        for outcome in diagnostics["outcomes"]
        for product in outcome["products"]
    ]
    assert diagnostics["outcome_count"] == 4
    assert diagnostics["successful_product_count"] == 7
    assert diagnostics["failed_product_count"] == 1
    assert any(
        error["stage"] == "serialize"
        and error["message"] == "synthetic serialization failure"
        for product in products
        for error in product["errors"]
    )
    assert len(body["products"]) == 2


def test_product_sanitization_failure_is_reported(reaction_client, monkeypatch):
    def fail_sanitize(_mol):
        raise ValueError("synthetic sanitization failure")

    monkeypatch.setattr(rdkit_router.Chem, "SanitizeMol", fail_sanitize)
    body = _request(
        reaction_client, "CCO", "[C:1]-[O:2]>>[C:1]-[O:2]"
    ).json()
    product = body["diagnostics"]["outcomes"][0]["products"][0]
    assert product["sanitized"] is False
    assert product["smiles"] == "CCO"
    assert product["errors"] == [
        {"stage": "sanitize", "message": "synthetic sanitization failure"}
    ]
    assert body["products"] == []


def test_stereo_helper_reports_unassigned_center_without_claiming_change():
    mol = Chem.MolFromSmiles("FC(Cl)(Br)I")
    stereo = rdkit_router._reaction_product_stereo(mol)
    assert stereo["mapped_centers"] == []
    assert len(stereo["unmapped_centers"]) == 1
    assert stereo["unmapped_centers"][0]["assigned"] is False
    assert stereo["input_comparison"] == "not_assessed"


def test_stereochemistry_diagnostic_error_is_local_to_product(
    reaction_client, monkeypatch
):
    def fail_stereo(_mol):
        raise RuntimeError("synthetic stereo diagnostic failure")

    monkeypatch.setattr(rdkit_router, "_reaction_product_stereo", fail_stereo)
    response = _request(
        reaction_client, "CCO", "[C:1]-[O:2]>>[C:1]-[O:2]"
    )
    assert response.status_code == 200
    body = response.json()
    product = body["diagnostics"]["outcomes"][0]["products"][0]
    assert body["products"] == ["CCO"]
    assert body["diagnostics"]["failed_product_count"] == 1
    assert product["stereochemistry"]["status"] == "error"
    assert product["errors"] == [
        {"stage": "stereochemistry", "message": "synthetic stereo diagnostic failure"}
    ]
