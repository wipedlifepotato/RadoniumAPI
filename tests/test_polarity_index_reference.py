"""Regression set of common solvents/solutes for the numeric polarity index.

Expected bands are qualitative solvent classes based on εr, experimental μ and
hydrogen bonding; they are deliberately broad so the test checks monotonic
behaviour, not fitting to a single molecule.
"""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app import app
from polarity import GradeKey

client = TestClient(app)

GRADE_SEQUENCE = [
    GradeKey.NONPOLAR,
    GradeKey.SLIGHTLY_NONPOLAR,
    GradeKey.MODERATELY_NONPOLAR,
    GradeKey.LOW_POLAR,
    GradeKey.MODERATELY_POLAR,
    GradeKey.POLAR,
    GradeKey.HIGHLY_POLAR,
]

# name, SMILES, lower grade, upper grade
REFERENCE = [
    ("hexane", "CCCCCC", GradeKey.NONPOLAR, GradeKey.SLIGHTLY_NONPOLAR),
    ("cyclohexane", "C1CCCCC1", GradeKey.NONPOLAR, GradeKey.SLIGHTLY_NONPOLAR),
    ("benzene", "c1ccccc1", GradeKey.NONPOLAR, GradeKey.SLIGHTLY_NONPOLAR),
    ("carbon tetrachloride", "ClC(Cl)(Cl)Cl",
     GradeKey.NONPOLAR, GradeKey.SLIGHTLY_NONPOLAR),
    ("toluene", "Cc1ccccc1", GradeKey.NONPOLAR, GradeKey.SLIGHTLY_NONPOLAR),
    ("diethyl ether", "CCOCC",
     GradeKey.SLIGHTLY_NONPOLAR, GradeKey.LOW_POLAR),
    ("chloroform", "ClC(Cl)Cl",
     GradeKey.SLIGHTLY_NONPOLAR, GradeKey.LOW_POLAR),
    ("dichloromethane", "ClCCl",
     GradeKey.SLIGHTLY_NONPOLAR, GradeKey.LOW_POLAR),
    ("THF", "C1CCOC1", GradeKey.SLIGHTLY_NONPOLAR, GradeKey.LOW_POLAR),
    ("ethyl acetate", "CCOC(C)=O",
     GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("acetone", "CC(C)=O", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("2-butanone", "CCC(C)=O", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("acetonitrile", "CC#N", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("nitromethane", "C[N+](=O)[O-]",
     GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("DMF", "CN(C)C=O", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("DMSO", "CS(C)=O", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("pyridine", "c1ccncc1", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("aniline", "Nc1ccccc1", GradeKey.LOW_POLAR, GradeKey.MODERATELY_POLAR),
    ("phenol", "Oc1ccccc1",
     GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("methanol", "CO", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("ethanol", "CCO", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("2-propanol", "CC(C)O", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("acetic acid", "CC(=O)O", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("water", "O", GradeKey.POLAR, GradeKey.HIGHLY_POLAR),
    ("ethylene glycol", "OCCO", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("glycerol", "OCC(O)CO", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("formamide", "NC=O", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("acetamide", "CC(N)=O", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("urea", "NC(N)=O", GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("benzoic acid", "O=C(O)c1ccccc1",
     GradeKey.MODERATELY_POLAR, GradeKey.POLAR),
    ("glucose (open chain)", "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",
     GradeKey.MODERATELY_POLAR, GradeKey.HIGHLY_POLAR),
    ("sucrose", "OCC1OC(O)C(O)C(O)C1OC1OCC(O)C(O)C1O",
     GradeKey.MODERATELY_POLAR, GradeKey.HIGHLY_POLAR),
]


@pytest.mark.parametrize("name,smiles,lower,upper", REFERENCE)
def test_reference_molecules_fall_in_expected_band(name, smiles, lower, upper):
    body = client.get(
        "/polarity/api/analyze", params={"smiles": smiles, "lang": "en"}
    ).json()
    verdict = body["verdict"]
    grade = GradeKey(verdict["grade_key"])

    assert 0.0 <= verdict["index"] <= 1.0
    assert GRADE_SEQUENCE.index(lower) <= GRADE_SEQUENCE.index(grade)
    assert GRADE_SEQUENCE.index(grade) <= GRADE_SEQUENCE.index(upper)
