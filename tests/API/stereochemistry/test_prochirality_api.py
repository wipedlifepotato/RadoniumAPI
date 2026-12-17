"""Prochirality API tests (pro-R/pro-S and Re/Si)."""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app import app


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


def test_prochirality_invalid_smiles_returns_400(client):
    r = client.get("/rdkit/api/prochirality", params={"smiles": "C1CC("})
    assert r.status_code == 400
    body = r.json()
    assert "detail" in body


def test_ethanol_has_one_pro_r_and_one_pro_s(client):
    r = client.get("/rdkit/api/prochirality", params={"smiles": "CCO"})
    assert r.status_code == 200
    body = r.json()

    assert body["summary"]["prochiral_sp3_centers"] == 1
    centers = [c for c in body["prochiral_centers"] if c["is_prochiral"]]
    assert len(centers) == 1
    center = centers[0]
    assert center["atom_symbol"] == "C"
    labels = {p["prochirality"] for p in center["probe_hydrogens"]}
    assert labels == {"pro-R", "pro-S"}
    cips = {p["resulting_cip"] for p in center["probe_hydrogens"]}
    assert cips == {"R", "S"}


def test_acetone_has_no_prochiral_faces(client):
    # Acetone carbonyl carbon has two identical methyl substituents -> not prochiral.
    r = client.get("/rdkit/api/prochirality", params={"smiles": "CC(=O)C"})
    assert r.status_code == 200
    body = r.json()
    assert body["summary"]["trigonal_prochiral_faces"] == 0


def test_butanone_has_prochiral_carbonyl_face(client):
    # Butanone: CCC(=O)C carbonyl carbon has O, ethyl, methyl -> Re/Si definable.
    r = client.get("/rdkit/api/prochirality", params={"smiles": "CCC(=O)C"})
    assert r.status_code == 200
    body = r.json()
    faces = [f for f in body["trigonal_faces"] if f["is_prochiral"]]
    # at least the carbonyl carbon should be detected
    carbonyl_faces = [f for f in faces if f["atom_symbol"] == "C" and any(s["symbol"] == "O" for s in f["substituents"])]
    assert len(carbonyl_faces) == 1
    face = carbonyl_faces[0]
    assert face["faces"]["re"]["model_normal_direction"] in ("plus_normal", "minus_normal")
    assert face["faces"]["si"]["model_normal_direction"] in ("plus_normal", "minus_normal")
    assert face["faces"]["re"]["model_normal_direction"] != face["faces"]["si"]["model_normal_direction"]
    # plus/minus mapping must be consistent
    mg = face["model_geometry"]
    assert mg["plus_normal_side"] in ("Re", "Si")
    assert mg["minus_normal_side"] in ("Re", "Si")
    assert mg["plus_normal_side"] != mg["minus_normal_side"]


def test_existing_chiral_center_does_not_break_response(client):
    r = client.get("/rdkit/api/prochirality", params={"smiles": "C[C@H](O)C(=O)O"})
    assert r.status_code == 200
    body = r.json()
    assert body["chiral_centers_count"] >= 1
    assert "prochiral_centers" in body
    assert "trigonal_faces" in body
    assert "summary" in body


def test_response_shape(client):
    r = client.get("/rdkit/api/prochirality", params={"smiles": "CCO"})
    assert r.status_code == 200
    body = r.json()
    for key in [
        "smiles",
        "input_smiles",
        "chiral_centers",
        "chiral_centers_count",
        "prochiral_centers",
        "prochiral_centers_count",
        "trigonal_faces",
        "trigonal_faces_count",
        "summary",
        "method",
        "limitations",
        "notes",
    ]:
        assert key in body
