"""NMR audit: characterization tests (spec section added after source review)."""
from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app import app


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


SHAPE_PROBES = [
    "CC",
    "CCO",
    "CC(=O)O",
    "CC(O)C(=O)O",
    "CCOC(C)=O",
    "CC(C)(C)O",
    "c1ccccc1",
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
]

TOP_KEYS = {"smiles", "proton_nmr", "carbon_nmr"}
PROTON_KEYS = {"group", "shift_range", "description", "multiplicity", "integration"}
CARBON_KEYS = {"atom_idx", "shift_range", "description"}


def nmr(client, smiles, **params):
    return client.get(
        "/rdkit/api/nmr", params={"smiles": smiles, **params}
    ).json()


# ---------------------------------------------------------------------------
# Characterization: behaviour that must survive every fix.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("smiles", SHAPE_PROBES)
def test_char_response_shape(client, smiles):
    body = nmr(client, smiles)
    assert set(body) == TOP_KEYS
    assert set(body["proton_nmr"]) == {"shifts"}
    assert set(body["carbon_nmr"]) == {"shifts"}
    for shift in body["proton_nmr"]["shifts"]:
        assert set(shift) == PROTON_KEYS
        assert isinstance(shift["shift_range"], list)
        assert len(shift["shift_range"]) == 2
        assert shift["shift_range"][0] <= shift["shift_range"][1]
        assert isinstance(shift["integration"], int)
        assert shift["integration"] > 0
        assert isinstance(shift["multiplicity"], str)
        assert shift["multiplicity"]
    for shift in body["carbon_nmr"]["shifts"]:
        assert set(shift) == CARBON_KEYS
        assert isinstance(shift["atom_idx"], int)
        assert len(shift["shift_range"]) == 2
        assert shift["shift_range"][0] <= shift["shift_range"][1]


def test_char_invalid_smiles_still_returns_400(client):
    r = client.get("/rdkit/api/nmr", params={"smiles": "C1CC("})
    assert r.status_code == 400
    assert r.json()["detail"] == "Invalid SMILES string"


def test_char_acetic_acid_known_correct_signals(client):
    body = nmr(client, "CC(=O)O")
    shifts = body["proton_nmr"]["shifts"]
    acid = [s for s in shifts if s["group"] == "COOH"]
    methyl = [s for s in shifts if s["group"] == "CH3"]
    assert len(acid) == 1
    assert acid[0]["shift_range"] == [10.5, 12.5]
    assert acid[0]["multiplicity"] == "s"
    assert acid[0]["integration"] == 1
    assert len(methyl) == 1
    assert methyl[0]["shift_range"] == [2.0, 2.3]
    assert methyl[0]["multiplicity"] == "s"
    assert methyl[0]["integration"] == 3


def test_char_ethanol_methyl_triplet_unchanged(client):
    methyl = [
        s for s in nmr(client, "CCO")["proton_nmr"]["shifts"] if s["group"] == "CH3"
    ]
    assert len(methyl) == 1
    assert methyl[0]["group"] == "CH3"
    assert methyl[0]["shift_range"] == [0.8, 1.2]
    assert methyl[0]["multiplicity"] == "t"
    assert methyl[0]["integration"] == 3


def test_char_13c_heavy_atom_indices_are_preserved(client):
    shifts = nmr(client, "CCO")["carbon_nmr"]["shifts"]
    assert [s["atom_idx"] for s in shifts] == [0, 1]
    assert shifts[0]["shift_range"] == [10, 30]


def test_char_existing_benzene_13c_shifts_are_aromatic(client):
    shifts = nmr(client, "c1ccccc1")["carbon_nmr"]["shifts"]
    assert shifts
    assert all(s["shift_range"] == [110, 160] for s in shifts)


def test_char_descriptions_are_localized(client):
    def methyl(lang):
        return next(
            s["description"]
            for s in nmr(client, "CC(=O)O", lang=lang)["proton_nmr"]["shifts"]
            if s["group"] == "CH3"
        )

    en, ru = methyl("en"), methyl("ru")
    assert en != ru
    assert "CH3" in en


# ---------------------------------------------------------------------------
# Spec: requirements from SPEC.md. These MUST fail before the fix.
# Sources: OpenStax 13.4, 13.6, 13.7, 13.11 (retrieved 2026-12-01).
# ---------------------------------------------------------------------------


def shifts_with(body, group, nucleus="proton"):
    return [
        s for s in body[f"{nucleus}_nmr"]["shifts"] if s.get("group") == group
    ]


@pytest.mark.parametrize(
    ("smiles", "group", "expected"),
    [
        ("CC(O)C(=O)O", "CH3", "d"),  # 1 vicinal H
        ("CC(C)O", "CH3", "d"),  # 1 vicinal H, two equivalent methyls
        ("CC(C)(C)O", "CH3", "s"),  # quaternary neighbour
        ("CO", "OCH3", "s"),  # carbon bonded to O, no vicinal H
        ("COC=O", "OCH3", "s"),
        ("CC=O", "CH3", "d"),  # aldehyde H is vicinal
        ("CCO", "CH3", "t"),  # 2 vicinal H (already correct before fix)
    ],
)
def test_spec_multiplicity_uses_n_plus_1(client, smiles, group, expected):
    found = shifts_with(nmr(client, smiles), group)
    assert len(found) == 1
    assert found[0]["multiplicity"] == expected


@pytest.mark.parametrize(
    ("smiles", "group", "count", "multiplicity"),
    [
        ("CC(C)(C)O", "CH3", 9, "s"),
        ("CC(C)O", "CH3", 6, "d"),
        ("CC(C)=O", "CH3", 6, "s"),
    ],
)
def test_spec_equivalent_protons_give_one_signal(
    client, smiles, group, count, multiplicity
):
    found = shifts_with(nmr(client, smiles), group)
    assert len(found) == 1
    assert found[0]["integration"] == count
    assert found[0]["multiplicity"] == multiplicity


def test_spec_symmetric_carbons_give_one_13c_line(client):
    for smiles in ("c1ccccc1", "C1CCCCC1"):
        shifts = nmr(client, smiles)["carbon_nmr"]["shifts"]
        assert len(shifts) == 1


@pytest.mark.parametrize(
    ("smiles", "group", "shift_range", "integration", "multiplicity"),
    [
        ("c1ccccc1", "Ar-H", [6.5, 8.0], 6, "s"),
        ("C1CCCCC1", "CH2", [1.2, 1.6], 12, "s"),
        ("CCO", "CH2-O", [3.3, 4.5], 2, "q"),
        ("CC(O)C(=O)O", "CH-O", [3.3, 4.5], 1, "q"),
        ("COC=O", "OCH3", [3.3, 4.5], 3, "s"),
        ("CC=O", "CHO", [9.7, 10.0], 1, "q"),
    ],
)
def test_spec_all_proton_classes_are_detected(
    client, smiles, group, shift_range, integration, multiplicity
):
    found = shifts_with(nmr(client, smiles), group)
    assert len(found) == 1
    assert found[0]["shift_range"] == shift_range
    assert found[0]["integration"] == integration
    assert found[0]["multiplicity"] == multiplicity


@pytest.mark.parametrize("smiles", ["CO", "CCO"])
def test_spec_13c_bonded_to_oxygen_is_downfield(client, smiles):
    shifts = nmr(client, smiles)["carbon_nmr"]["shifts"]
    assert any(s["shift_range"] == [50, 90] for s in shifts)


def test_spec_alkene_carbons_are_sp2(client):
    shifts = nmr(client, "C=CC")["carbon_nmr"]["shifts"]
    assert sum(1 for s in shifts if s["shift_range"] == [110, 160]) == 2


def test_spec_docstring_declares_heuristic_and_limitations():
    from rdkit_router import estimate_nmr

    doc = (estimate_nmr.__doc__ or "").lower()
    assert "n + 1" in doc
    assert "equivalent" in doc
    assert "heuristic" in doc
    assert "oh" in doc
