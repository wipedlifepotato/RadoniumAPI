"""Targeted regression tests for polarity.py implementation fixes.

These check implementation correctness (SMARTS, dead weights, duplicated logP,
heuristic floors), not agreement with experimental solvent data.
"""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

import polarity
from app import app
from polarity import (
    GradeKey,
    POLAR_GROUP_KEYS,
    POLARITY_INDEX_WEIGHTS,
    StructuralClassKey,
    TextKey,
    analyse,
    features,
    grade_from_index,
    norm,
    polarity_index,
)

client = TestClient(app)

CARBONYLS = [
    ("acetone", "CC(C)=O", "aprotic_polar"),
    ("acetaldehyde", "CC=O", "aprotic_polar"),
    ("acetamide", "CC(N)=O", "protic_polar"),
    ("DMF", "CN(C)C=O", "aprotic_polar"),
    ("acetic acid", "CC(=O)O", "protic_polar"),
    ("ethyl acetate", "CCOC(C)=O", "aprotic_low_polar"),
    ("acetic anhydride", "CC(=O)OC(C)=O", "aprotic_polar"),
    ("methyl carbamate", "COC(N)=O", "protic_polar"),
]

NOT_CARBONYLS = [
    "CC(=S)C",          # thiocarbonyl
    "C[N+](=O)[O-]",    # nitro
    "CS(C)=O",          # sulfoxide
    "C=C=O",            # ketene: cumulated C=C=O
    "O=C=O",            # carbon dioxide
    "[C-]#[O+]",        # carbon monoxide
    "CCCCCC",           # alkane
]

CONTROL_GRADES = [
    ("O", GradeKey.POLAR),
    ("CO", GradeKey.POLAR),
    ("CCO", GradeKey.MODERATELY_POLAR),
    ("CC#N", GradeKey.LOW_POLAR),
    ("C[N+](=O)[O-]", GradeKey.MODERATELY_POLAR),
    ("c1ccncc1", GradeKey.LOW_POLAR),
    ("CCCCCC", GradeKey.NONPOLAR),
    ("c1ccccc1", GradeKey.NONPOLAR),
    ("ClC(Cl)Cl", GradeKey.SLIGHTLY_NONPOLAR),
    ("CS(C)=O", GradeKey.MODERATELY_POLAR),
]


@pytest.mark.parametrize("name,smiles,struct", CARBONYLS)
def test_carbonyl_group_is_detected_once_per_molecule(name, smiles, struct):
    f = features(smiles, "en")

    assert f["groups"].count("carbonyl") == 1
    assert polarity.structural_class(f) is StructuralClassKey(struct)
    assert polarity_index(f) is not None


def test_two_carbonyls_still_yield_one_group_flag():
    f = features("CC(=O)OC(C)=O", "en")  # acetic anhydride, two C=O

    assert f["groups"].count("carbonyl") == 1
    assert polarity_index(f) is not None


@pytest.mark.parametrize("smiles", NOT_CARBONYLS)
def test_no_false_carbonyl_matches(smiles):
    assert "carbonyl" not in features(smiles, "en")["groups"]


def test_dead_ionic_weight_is_removed():
    assert "ionic" not in POLARITY_INDEX_WEIGHTS

    cation = analyse("[NH4+]", "rational", "O", "en")["verdict"]
    anion = analyse("[Cl-]", "rational", "O", "en")["verdict"]
    for verdict in (cation, anion):
        assert verdict["index"] is None
        assert verdict["grade_key"] == GradeKey.UNAVAILABLE.value


def test_net_zero_zwitterion_keeps_its_local_charge_evidence():
    # A net-zero zwitterion is not "ionic" by formal charge.  Its μ comes from
    # the neutral-molecule model, so the index remains a structural hint only.
    f = features("[NH3+]CC(=O)[O-]", "en")

    assert f["net_formal_charge"] == 0
    assert f["local_formal_charges"] is True
    assert f["ionic"] is False
    assert polarity_index(f) is not None


def test_logp_is_counted_only_once_and_weights_are_not_renormalised():
    assert "hydrophilic" not in POLARITY_INDEX_WEIGHTS
    assert round(sum(POLARITY_INDEX_WEIGHTS.values()), 2) == 0.90

    f = features("CO", "en")  # negative logP exercises the remaining term
    w = POLARITY_INDEX_WEIGHTS
    groups = set(f["groups"])
    expected = (
        w["mu"] * norm(f["mu"], 3.0)
        + w["tpsa"] * norm(f["tpsa"], 60.0)
        + w["hbd"] * (1.0 if f["hbd"] else 0.0)
        + w["hba"] * norm(min(f["hba"], 3), 3.0)
        + w["polar_group"] * (1.0 if groups & POLAR_GROUP_KEYS else 0.0)
        + w["aromatic_acceptor"]
        * (1.0 if "aromatic" in groups and f["hba"] > 0 else 0.0)
        + w["negative_logp"] * norm(max(0.0, -f["logp"]), 3.0)
    )

    assert polarity_index(f) == round(max(0.0, min(1.0, expected)), 4)


def test_class_floor_does_not_override_a_physical_system(monkeypatch):
    original = polarity.features

    def with_rational(smiles, lang):
        f = dict(original(smiles, lang))
        f["p0"] = 0.02  # rational scale becomes available and non-polar
        return f

    monkeypatch.setattr(polarity, "features", with_rational)
    verdict = analyse("CC(=O)O", "rational", "O", "en")["verdict"]

    assert verdict["selected_available"] is True
    assert verdict["class_floor_key"] == GradeKey.MODERATELY_POLAR.value
    assert verdict["grade_key"] == verdict["consensus_grade_key"]

    body = client.get(
        "/polarity/api/analyze",
        params={"smiles": "CC(=O)O", "lang": "en"},
    ).json()
    assert body["verdict"]["class_floor_key"] == GradeKey.MODERATELY_POLAR.value
    assert TextKey.RULE_INDEX_FLOOR.value not in body["flags"]["rule_keys"]


@pytest.mark.parametrize("smiles,expected", CONTROL_GRADES)
def test_control_grades_are_stable(smiles, expected):
    body = client.get(
        "/polarity/api/analyze", params={"smiles": smiles, "lang": "en"}
    )
    verdict = body.json()["verdict"]

    assert GradeKey(verdict["grade_key"]) is expected
    assert verdict["index_grade_key"] == grade_from_index(verdict["index"]).value


@pytest.mark.parametrize("smiles", ["[NH4+]", "[Cl-]", "[NH3+]CC(=O)[O-]", "CC(=O)O.O", "CCCCCC"])
def test_unavailable_and_available_values_stay_explicit(smiles):
    body = client.get(
        "/polarity/api/analyze", params={"smiles": smiles, "lang": "en"}
    )
    assert body.status_code == 200
    verdict = body.json()["verdict"]

    assert "index" in verdict
    assert "index_grade_key" in verdict
    assert "class_floor_key" in verdict
    if verdict["index"] is None:
        assert verdict["index_grade_key"] == GradeKey.UNAVAILABLE.value
    else:
        assert 0.0 <= verdict["index"] <= 1.0
