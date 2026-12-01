"""Stereochemistry audit: characterization + spec tests (see SPEC.md)."""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app import app
from rdkit_router import enumerate_stereoisomers


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


PROBES = [
    "C[C@H](O)C(=O)O",
    "C[C@@H](O)C(=O)O",
    "CC(O)C(=O)O",
    "OC(=O)C(O)C(O)C(=O)O",
    "C/C=C/C",
    "C/C=C\\C",
]

RESPONSE_KEYS = {
    "smiles",
    "stereoisomers",
    "count",
    "chiral_centers",
    "chiral_centers_count",
    "max_theoretical_stereoisomers",
    "formula",
}


# ---------------------------------------------------------------------------
# Characterization: freeze behaviour that must NOT change during the fix.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("smiles", PROBES)
def test_char_response_shape_and_count_invariant(client, smiles):
    r = client.get("/rdkit/api/stereoisomers", params={"smiles": smiles})
    assert r.status_code == 200
    body = r.json()
    assert set(body) == RESPONSE_KEYS
    assert body["count"] == len(body["stereoisomers"])
    assert len(set(body["stereoisomers"])) == len(body["stereoisomers"])
    assert body["chiral_centers_count"] == len(body["chiral_centers"])


def test_char_meso_tartaric_yields_three_unique_isomers(client):
    r = client.get(
        "/rdkit/api/stereoisomers",
        params={"smiles": "OC(=O)C(O)C(O)C(=O)O"},
    )
    # OpenStax 5.7: two enantiomers + one meso form.
    assert r.json()["count"] == 3


def test_char_invalid_smiles_still_returns_400(client):
    for endpoint in ("/rdkit/api/stereoisomers", "/api/get_chiral"):
        r = client.get(endpoint, params={"smiles": "C1CC("})
        assert r.status_code == 400
        assert r.json()["detail"] == "Invalid SMILES string"


@pytest.mark.parametrize(
    ("smiles", "expected_cip"),
    [("C[C@H](O)C(=O)O", "S"), ("C[C@@H](O)C(=O)O", "R")],
)
def test_char_assigned_lactic_cip_labels_are_stable(client, smiles, expected_cip):
    body = client.get("/api/get_chiral", params={"smiles": smiles}).json()
    assert body["centers_count"] == 1
    assert body["centers"][0][1] == expected_cip


# ---------------------------------------------------------------------------
# Spec: encodes requirements from SPEC.md. These MUST fail before the fix.
# ---------------------------------------------------------------------------


def test_spec_formula_marks_two_power_n_as_upper_bound(client):
    body = client.get(
        "/rdkit/api/stereoisomers",
        params={"smiles": "OC(=O)C(O)C(O)C(=O)O"},
    ).json()
    assert body["count"] == 3
    assert body["max_theoretical_stereoisomers"] == 4
    assert "upper bound" in body["formula"]
    assert "3 unique" in body["formula"]


def test_spec_lactic_assigned_input_formula_reports_single_enumerated_isomer(client):
    body = client.get(
        "/rdkit/api/stereoisomers",
        params={"smiles": "C[C@H](O)C(=O)O"},
    ).json()
    assert body["count"] == 1
    assert body["max_theoretical_stereoisomers"] == 2
    assert "1 unique" in body["formula"]


def test_spec_ez_double_bond_contributes_to_upper_bound(client):
    for smiles in ("C/C=C/C", "C/C=C\\C"):
        body = client.get(
            "/rdkit/api/stereoisomers", params={"smiles": smiles}
        ).json()
        assert body["chiral_centers_count"] == 0
        assert body["max_theoretical_stereoisomers"] == 2
        assert body["count"] == 1  # fully specified double bond is not perturbed


POLYOL_24_ATOMS = "CC(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C"


def test_spec_new_stereo_perception_finds_all_centers(client):
    # RDKit new implementation finds 11; legacy FindMolChiralCenters finds 10.
    body = client.get("/api/get_chiral", params={"smiles": POLYOL_24_ATOMS}).json()
    assert body["centers_count"] == 11
    assert len(body["centers"]) == 11


def test_spec_at_sign_is_not_r_or_s(client):
    # OpenSMILES/Daylight: label depends on neighbour order, not on CIP.
    at = client.get(
        "/api/get_chiral", params={"smiles": "C[C@H](O)C(=O)O"}
    ).json()["centers"][0][1]
    at_at = client.get(
        "/api/get_chiral", params={"smiles": "C[C@@H](O)C(=O)O"}
    ).json()["centers"][0][1]
    assert {at, at_at} == {"R", "S"}
    assert at != at_at


def test_spec_docstring_does_not_claim_two_power_n_is_the_count():
    doc = enumerate_stereoisomers.__doc__ or ""
    assert "upper bound" in doc.lower()
    assert "known compound" in doc.lower()
    assert "CC(O)C(=O)O" in doc  # reproducible example
    assert "The number of stereoisomers is 2^N" not in doc
