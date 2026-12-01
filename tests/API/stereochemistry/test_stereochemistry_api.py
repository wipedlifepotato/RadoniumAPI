"""Stereochemistry audit: characterization + spec tests (see SPEC.md)."""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient
from rdkit import Chem

import rdkit_router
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
    assert "cap reached" not in body["formula"]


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


# ---------------------------------------------------------------------------
# Spec: cyclic sugars and oligosaccharides, cross-checked against PubChem.
# Structures retrieved 2026-12-01 via PubChem PUG REST / ChEBI fixture.
# ---------------------------------------------------------------------------

SUGARS = [
    # name, SMILES, stereocentres, published InChIKey
    (
        "alpha_D_glucopyranose",
        "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        5,
        "WQZGKKKJIJFFOK-DVKNGEFBSA-N",
    ),
    (
        "beta_D_glucopyranose",
        "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        5,
        "WQZGKKKJIJFFOK-VFUOTHLCSA-N",
    ),
    (
        "sucrose",
        "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O",
        9,
        "CZMRCDWAGMRECN-UGDNZRGBSA-N",
    ),
    (
        "maltose",
        "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O",
        10,
        "GUBGYTABKSRVRQ-QUYVBRFLSA-N",
    ),
    (
        "lactose",
        "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O",
        10,
        "GUBGYTABKSRVRQ-DCSYEGIMSA-N",
    ),
    (
        "raffinose",
        "C([C@@H]1[C@@H]([C@@H]([C@H]([C@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@H](O2)O[C@]3([C@H]([C@@H]([C@H](O3)CO)O)O)CO)O)O)O)O)O)O)O",
        14,
        "MUPFEKGTMRGPLJ-ZQSKZDJDSA-N",
    ),
]


@pytest.mark.parametrize(("name", "smiles", "centers", "inchikey"), SUGARS)
def test_spec_real_sugar_matches_pubchem(client, name, smiles, centers, inchikey):
    body = client.get("/rdkit/api/stereoisomers", params={"smiles": smiles}).json()
    assert body["chiral_centers_count"] == centers
    assert body["count"] == 1  # fully specified structure is not perturbed
    converted = client.get("/api/convert", params={"smiles": smiles}).json()
    assert converted["inchikey"] == inchikey


def test_spec_anomers_differ_only_in_inchikey_second_block(client):
    alpha = client.get(
        "/api/convert", params={"smiles": SUGARS[0][1]}
    ).json()["inchikey"]
    beta = client.get(
        "/api/convert", params={"smiles": SUGARS[1][1]}
    ).json()["inchikey"]
    assert alpha.split("-")[0] == beta.split("-")[0]
    assert alpha.split("-")[1] != beta.split("-")[1]


@pytest.mark.parametrize(
    ("smiles", "expected_count"),
    [
        ("OCC1OC(O)C(O)C(O)C1O", 32),  # cyclic: 4 + anomeric C1
        ("OCC(O)C(O)C(O)C(O)C=O", 16),  # open chain: 4 centres
    ],
)
def test_spec_unassigned_glucose_configuration_space(client, smiles, expected_count):
    body = client.get("/rdkit/api/stereoisomers", params={"smiles": smiles}).json()
    assert body["chiral_centers_count"] == (5 if expected_count == 32 else 4)
    assert body["count"] == expected_count
    assert "cap reached" not in body["formula"]


def test_spec_cap_reached_is_disclosed(client, monkeypatch):
    """Programmatic contract: hitting RDKit's cap must be visible in `formula`."""

    def fake_enumerate(mol, options):
        assert options.maxIsomers == rdkit_router._stereo_max_isomers()
        return [Chem.MolFromSmiles("C") for _ in range(options.maxIsomers)]

    monkeypatch.setattr(rdkit_router, "EnumerateStereoisomers", fake_enumerate)
    body = client.get(
        "/rdkit/api/stereoisomers", params={"smiles": "C[C@H](O)C(=O)O"}
    ).json()
    assert body["count"] == 1024
    assert "cap reached" in body["formula"]
    assert "may be a subset" in body["formula"]


@pytest.mark.parametrize("configured_cap", [2, 0])
def test_spec_cap_is_read_from_config(client, tmp_path, monkeypatch, configured_cap):
    (tmp_path / "config.ini").write_text(
        f"[stereochemistry]\nmax_isomers = {configured_cap}\n", encoding="utf-8"
    )
    monkeypatch.chdir(tmp_path)
    body = client.get(
        "/rdkit/api/stereoisomers", params={"smiles": "CC(O)C(=O)O"}
    ).json()
    assert body["count"] == 2  # two enantiomers of lactic acid
    if configured_cap:
        assert f"maxIsomers={configured_cap} cap reached" in body["formula"]
    else:
        assert "cap reached" not in body["formula"]
