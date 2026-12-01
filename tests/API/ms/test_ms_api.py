"""Offline regression tests for the MS1 endpoint.

Phase 2.1 targets:

* charged species must not return a plausible but incorrect pattern;
* neutral isotope peaks must use real element-specific mass spacing;
* internal distribution failures must be 500, not 400, and must not leak
  exception text;
* the public JSON shape and the neutral-molecule behaviour stay unchanged.

Reference masses and abundances are NIST/CIAAW values (accessed 2026-12-01),
combined here independently of the production helpers.  They are not values
read back from PyOpenMS.
"""

from __future__ import annotations

import sys

import pytest
from fastapi.testclient import TestClient

import rdkit_router
from app import app

MS_PATH = "/rdkit/api/ms"
CHARGE_ERROR = "Unsupported molecular formula or charge"


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as test_client:
        yield test_client


def _get(client, smiles):
    return client.get(MS_PATH, params={"smiles": smiles})


def _ok(client, smiles):
    response = _get(client, smiles)
    assert response.status_code == 200, response.text
    return response.json()


# NIST/CIAAW isotope masses (u) and abundances, accessed 2026-12-01.
ISOTOPES = {
    "H": [(1.00782503223, 0.999885), (2.01410177812, 0.000115)],
    "C": [(12.0, 0.9893), (13.00335483507, 0.0107)],
    "N": [(14.00307400443, 0.99636), (15.00010889888, 0.00364)],
    "O": [
        (15.99491461957, 0.99757),
        (16.99913175650, 0.00038),
        (17.99915961286, 0.00205),
    ],
    "F": [(18.99840316273, 1.0)],
    "S": [
        (31.9720711744, 0.9499),
        (32.9714589098, 0.0075),
        (33.967867004, 0.0425),
        (35.96708071, 0.0001),
    ],
    "Cl": [(34.968852682, 0.7576), (36.965902602, 0.2424)],
    "Br": [(78.9183376, 0.5069), (80.9162897, 0.4931)],
    "Si": [
        (27.97692653465, 0.92223),
        (28.97649466490, 0.04685),
        (29.973770136, 0.03092),
    ],
}

COMPOSITIONS = {
    "benzene": ("c1ccccc1", {"C": 6, "H": 6}),
    "ethanol": ("CCO", {"C": 2, "H": 6, "O": 1}),
    "Br2": ("BrBr", {"Br": 2}),
    "CHBr3": ("BrC(Br)Br", {"C": 1, "H": 1, "Br": 3}),
    "CCl4": ("ClC(Cl)(Cl)Cl", {"C": 1, "Cl": 4}),
    "CH2Cl2": ("ClCCl", {"C": 1, "H": 2, "Cl": 2}),
    "CH2BrCl": ("ClCBr", {"C": 1, "H": 2, "Br": 1, "Cl": 1}),
    "SF6": ("FS(F)(F)(F)(F)F", {"S": 1, "F": 6}),
    "TMS": ("C[Si](C)(C)C", {"C": 4, "H": 12, "Si": 1}),
}


def _independent_distribution(composition):
    """Convolve NIST/CIAAW isotope tables without using production code."""
    distribution = {0.0: 1.0}
    for element, count in composition.items():
        for _ in range(count):
            extended = {}
            for mass, probability in distribution.items():
                for isotope_mass, isotope_probability in ISOTOPES[element]:
                    key = round(mass + isotope_mass, 9)
                    extended[key] = (
                        extended.get(key, 0.0)
                        + probability * isotope_probability
                    )
            distribution = extended
    return distribution


def _nearest(peaks, mass):
    return min(peaks, key=lambda peak: abs(peak["m_z"] - mass))


@pytest.mark.parametrize("name", sorted(COMPOSITIONS))
def test_fine_isotope_positions_and_intensities_match_nist(client, name):
    smiles, composition = COMPOSITIONS[name]
    result = _ok(client, smiles)
    peaks = result["isotope_pattern"]
    reference = _independent_distribution(composition)
    total = sum(reference.values())

    checked = 0
    for mass, probability in sorted(reference.items()):
        intensity_percent = probability / total * 100.0
        # Compare every reference peak that survives the public 4-decimal
        # percentage rounding.  Below that floor the endpoint deliberately
        # reports zero and drops the position.
        if intensity_percent < 0.0001:
            continue
        got = _nearest(peaks, mass)
        assert abs(got["m_z"] - mass) <= 5e-4, (name, mass, got)
        assert abs(got["intensity_percent"] - intensity_percent) <= 0.1, (
            name,
            mass,
            intensity_percent,
            got,
        )
        checked += 1

    assert checked > 0
    assert all(peak["intensity_percent"] > 0 for peak in peaks)


def test_halogen_envelopes_are_complete_and_not_truncated(client):
    br2 = _ok(client, "BrBr")["isotope_pattern"]
    assert [(p["m_z"], p["intensity_percent"]) for p in br2] == [
        (157.8367, 25.6948),
        (159.8346, 49.9905),
        (161.8326, 24.3148),
    ]

    cbr3 = _ok(client, "BrC(Br)Br")["isotope_pattern"]
    assert abs(_nearest(cbr3, 253.7587)["m_z"] - 253.7587) <= 5e-4
    assert abs(_nearest(cbr3, 255.7567)["m_z"] - 255.7567) <= 5e-4

    ccl4 = _ok(client, "ClC(Cl)(Cl)Cl")["isotope_pattern"]
    for expected in (155.8695, 157.8666, 159.8636):
        assert abs(_nearest(ccl4, expected)["m_z"] - expected) <= 5e-4


def test_halogen_spacing_does_not_use_the_carbon_step(client):
    br2 = _ok(client, "BrBr")["isotope_pattern"]
    ccl4 = _ok(client, "ClC(Cl)(Cl)Cl")["isotope_pattern"]

    br_step = br2[1]["m_z"] - br2[0]["m_z"]
    # CCl4 M+1 is the 13C peak; the first chlorine isotope shift is M+2.
    cl_step = ccl4[2]["m_z"] - ccl4[0]["m_z"]
    assert abs(br_step - 1.997954) <= 1e-3
    assert abs(cl_step - 1.997050) <= 1e-3
    assert abs(br_step - 1.003355) > 0.9
    assert abs(cl_step - 1.003355) > 0.9


@pytest.mark.parametrize(
    "smiles",
    [
        "CC[NH3+]",  # ethylammonium
        "[Na+]",
        "[K+]",
        "[NH4+]",
        "[NH3+]CC[NH3+]",  # +2
        "C[N+](C)(C)CC[N+](C)(C)C",  # +2
    ],
)
def test_charged_species_are_rejected_instead_of_returning_false_success(
    client, smiles
):
    response = _get(client, smiles)
    assert response.status_code == 400, response.text
    assert response.json()["detail"] == CHARGE_ERROR


@pytest.mark.parametrize("smiles", ["CC(=O)[O-]", "[Cl-]"])
def test_anions_continue_to_be_safely_rejected(client, smiles):
    response = _get(client, smiles)
    assert response.status_code == 400, response.text
    assert response.json()["detail"] == CHARGE_ERROR


def test_zwitterion_is_a_neutral_species(client):
    result = _ok(client, "[NH3+]CC(=O)[O-]")
    assert result["molecular_formula"] == "C2H5NO2"
    assert result["exact_mass"] == pytest.approx(75.032028, abs=1e-6)
    assert result["isotope_pattern"][0]["m_z"] == pytest.approx(
        75.032029, abs=5e-4
    )
    assert result["isotope_pattern"][0]["intensity_percent"] > 90.0


@pytest.mark.parametrize(
    "smiles, exact_mass, first_peak",
    [
        ("[B]", 11.009305, 10.0129),
        ("[Li]", 7.016003, 6.0151),
        ("[Fe]", 55.934936, 53.9396),
        ("[U]", 238.050788, 234.0410),
        ("[Sn]", 119.902201, 111.9048),
    ],
)
def test_lightest_peak_is_not_reported_as_the_monoisotopic_mass(
    client, smiles, exact_mass, first_peak
):
    result = _ok(client, smiles)
    # ``exact_mass`` keeps its established monoisotopic (most abundant
    # isotope) meaning.  The first isotope peak is the lightest isotopologue,
    # which is a different physical quantity for these elements.
    assert result["exact_mass"] == pytest.approx(exact_mass, abs=1e-5)
    assert result["isotope_pattern"][0]["m_z"] == pytest.approx(
        first_peak, abs=5e-5
    )
    assert result["exact_mass"] != result["isotope_pattern"][0]["m_z"]


def test_isotope_labels_are_preserved_by_rdkit_to_pyopenms_conversion(client):
    carbon13 = _ok(client, "[13CH4]")
    deuterated = _ok(client, "[2H]O[2H]")
    nitrogen15 = _ok(client, "[15NH3]")

    assert carbon13["molecular_formula"] == "(13)CH4"
    assert carbon13["isotope_pattern"][0]["m_z"] == pytest.approx(
        17.0347, abs=5e-5
    )
    assert deuterated["molecular_formula"] == "(2)H2O"
    assert deuterated["isotope_pattern"][0]["m_z"] == pytest.approx(
        20.0231, abs=5e-5
    )
    assert nitrogen15["molecular_formula"] == "H3(15)N"
    assert nitrogen15["isotope_pattern"][0]["m_z"] == pytest.approx(
        18.0236, abs=5e-5
    )


def test_invalid_smiles_is_a_client_error(client):
    response = _get(client, "not_a_smiles")
    assert response.status_code == 400
    assert response.json()["detail"] == "Invalid SMILES string"


def test_unknown_isotope_is_a_controlled_client_error(client):
    response = _get(client, "[14CH4]")
    assert response.status_code == 400
    assert response.json()["detail"] == CHARGE_ERROR
    assert "Unknown element" not in response.text


def test_internal_runtime_error_is_500_and_does_not_leak(client, monkeypatch):
    def explode(_formula):
        raise RuntimeError("SECRET_INTERNAL_DETAIL")

    monkeypatch.setattr(rdkit_router, "_complete_isotope_distribution", explode)
    response = _get(client, "CCO")
    assert response.status_code == 500
    assert response.json()["detail"] == "MS1 calculation failed"
    assert "SECRET_INTERNAL_DETAIL" not in response.text


def test_internal_value_error_is_500_and_does_not_leak(client, monkeypatch):
    def explode(_formula):
        raise ValueError("SECRET_INTERNAL_DETAIL")

    monkeypatch.setattr(rdkit_router, "_complete_isotope_distribution", explode)
    response = _get(client, "CCO")
    assert response.status_code == 500
    assert response.json()["detail"] == "MS1 calculation failed"
    assert "SECRET_INTERNAL_DETAIL" not in response.text


def test_missing_pyopenms_is_500(client, monkeypatch):
    monkeypatch.setitem(sys.modules, "pyopenms", None)
    response = _get(client, "CCO")
    assert response.status_code == 500
    assert response.json()["detail"] == "MS1 engine is unavailable"