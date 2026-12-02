"""Scientific regression tests for the SMILES-only polarity API.

The control set covers symmetric nonpolar molecules, halogenated dipoles,
carbonyl/protic organics, water and an ion.  Assertions check chemical meaning
and provenance, not merely HTTP status codes.
"""

import math
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

import polarity
from app import app
from polarity import (
    EvidenceKey,
    FeatureFlag,
    GradeKey,
    GroupKey,
    Lang,
    PolarityFlag,
    TextKey,
    _boltzmann_weights,
    _charge_sum_tolerance,
    _dipole_vector,
    dipole_debye,
    features,
    normalise_p0,
    resolve_verdict,
    tx,
)

client = TestClient(app)

TEST_SMILES = [
    "ClC(Cl)(Cl)Cl",  # CCl4, symmetric
    "ClC(Cl)Cl",      # CHCl3
    "ClCCl",          # CH2Cl2
    "c1ccccc1",       # benzene, symmetric π system
    "CC(=O)C",        # acetone, HBA only
    "CCO",            # ethanol, HBD + HBA
    "CO",             # methanol, HBD + HBA
    "O",              # water, not an ESOL organic solute
    "CC(=O)O",        # acetic acid, OH oxygen is not double-counted
    "CC#N",           # acetonitrile, nitrile dipole
    "C[N+](=O)[O-]",  # nitromethane, neutral zwitterionic resonance form
]


def analyse(smiles, lang="en", system="rational", solvent="O"):
    response = client.get(
        "/polarity/api/analyze",
        params={
            "smiles": smiles,
            "system": system,
            "solvent_smiles": solvent,
            "lang": lang,
        },
    )
    assert response.status_code == 200
    return response.json()


def params_by_key(body):
    return {row["key"]: row for row in body["parameters"]}


def flags_of(body):
    return set(body["flags"]["features"])


def applied_of(body):
    return {row["key"]: row for row in body["mechanisms"]["applied"]}


def excluded_of(body):
    return {row["key"]: row for row in body["mechanisms"]["excluded"]}


def test_flags_are_composed_with_or_and_checked_with_and():
    flags = FeatureFlag.DIPOLE | FeatureFlag.PROTIC | FeatureFlag.HBD | FeatureFlag.HBA
    assert flags & FeatureFlag.DIPOLE
    assert flags & (FeatureFlag.HBD | FeatureFlag.HBA)
    assert not flags & FeatureFlag.IONIC

    votes = PolarityFlag.NONPOLAR | PolarityFlag.POLAR
    assert votes & PolarityFlag.POLAR
    assert not votes & FeatureFlag.IONIC

    lewis = FeatureFlag.LEWIS_DONOR | FeatureFlag.LEWIS_ACCEPTOR
    assert lewis & FeatureFlag.LEWIS_DONOR
    assert lewis & FeatureFlag.LEWIS_ACCEPTOR
    assert not (FeatureFlag.LEWIS_DONOR & FeatureFlag.LEWIS_ACCEPTOR)


def test_verdict_follows_consensus_and_marks_unavailable_selection():
    cases = [
        (GradeKey.POLAR, GradeKey.MODERATELY_POLAR, True, TextKey.RULE_CONSENSUS),
        (GradeKey.NONPOLAR, GradeKey.NONPOLAR, True, TextKey.RULE_SELECTED),
        (None, GradeKey.UNAVAILABLE, True, TextKey.RULE_CONSENSUS),
        (None, GradeKey.MODERATELY_POLAR, False, TextKey.RULE_UNAVAILABLE_SELECTED),
    ]
    for selected, consensus, available, rule in cases:
        verdict, rules = resolve_verdict(selected, consensus, available)
        assert verdict is consensus
        assert rules == [rule]


@pytest.mark.parametrize("smiles", TEST_SMILES)
def test_mu_is_a_single_force_field_charge_model_with_explicit_units(smiles):
    body = analyse(smiles)
    info = body["dipole"]["info"]
    mu_row = params_by_key(body)["mu"]

    assert body["dipole"]["value"] is not None
    assert info["applicable"] is True
    assert info["charge_model"] == "Gasteiger"
    assert info["force_field"] in {"MMFF94", "UFF"}
    assert info["geometry"] == "ETKDGv3"
    assert info["averaging"] == tx("en", TextKey.MU_INFO_AVERAGING)
    assert info["conformers"] == 20
    assert info["optimized_conformers"] == 20
    assert info["converged"] is True
    assert info["convergence"]["converged"] is True
    assert info["convergence"]["delta_D"] <= info["convergence"]["tolerance_D"]
    assert info["quantity"] == "Boltzmann RMS magnitude of conformer dipole magnitudes"
    assert set(info["conformer_dipoles"]) == {
        "mean_modulus_D",
        "modulus_of_mean_vector_D",
        "rms_D",
    }
    assert info["conformer_dipoles"]["rms_D"] == pytest.approx(
        body["dipole"]["value"], abs=0.006
    )
    assert math.isfinite(info["charge_sum"])
    assert info["units"] == "D"
    assert "4.803" in info["conversion"]
    assert info["limitation"]
    assert "not an experimental value" in info["limitation"]
    assert "MMFF/UFF" not in info["geometry"]

    assert mu_row["evidence"] == EvidenceKey.MODEL_PREDICTION.value
    assert "Gasteiger" in mu_row["method"]
    assert "Gasteiger" in mu_row["source"]
    assert mu_row["value"] == body["dipole"]["value"]
    assert (FeatureFlag.DIPOLE.name in flags_of(body)) == (
        body["dipole"]["value"] >= 0.3
    )


def fresh_mol(smiles):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return Chem.AddHs(mol)


def test_conformer_dipole_quantities_are_separate_and_marked():
    info = analyse("CCO")["dipole"]["info"]
    values = info["conformer_dipoles"]

    assert values["mean_modulus_D"] == pytest.approx(values["rms_D"], abs=0.01)
    assert values["modulus_of_mean_vector_D"] < values["rms_D"]
    assert "diagnostic only" in info["alignment"]
    assert info["origin"].startswith("unweighted atom centroid")


def test_dipole_magnitude_is_invariant_to_origin_and_rotation(monkeypatch):
    baseline, _ = dipole_debye(fresh_mol("CCO"), "en")
    mode = {"value": "translate"}

    def transform(mol):
        for conf in mol.GetConformers():
            for index in range(mol.GetNumAtoms()):
                pos = conf.GetAtomPosition(index)
                if mode["value"] == "translate":
                    new = Point3D(pos.x + 10.0, pos.y - 5.0, pos.z + 3.0)
                else:
                    new = Point3D(-pos.y, pos.x, pos.z)
                conf.SetAtomPosition(index, new)

    original_embed = polarity.AllChem.EmbedMultipleConfs

    def embedding(mol, *args, **kwargs):
        conf_ids = original_embed(mol, *args, **kwargs)
        transform(mol)
        return conf_ids

    monkeypatch.setattr(polarity.AllChem, "EmbedMultipleConfs", embedding)
    for mode["value"] in ("translate", "rotate"):
        value, info = dipole_debye(fresh_mol("CCO"), "en")
        assert info["applicable"] is True
        assert value == pytest.approx(baseline, abs=0.01)


def test_same_seed_reproduces_result_and_other_seeds_stay_within_tolerance(monkeypatch):
    first, _ = dipole_debye(fresh_mol("CCO"), "en")
    second, _ = dipole_debye(fresh_mol("CCO"), "en")
    assert first == second

    monkeypatch.setattr(polarity, "MU_SEED", 7)
    other, info = dipole_debye(fresh_mol("CCO"), "en")
    tolerance = max(
        info["convergence"]["tolerance_D"], polarity.MU_CONVERGENCE_REL_TOL * first
    )
    assert abs(other - first) <= tolerance


@pytest.mark.parametrize(
    "bad_value, reason",
    [
        ("missing", TextKey.MU_UNAVAILABLE_CHARGES_MISSING),
        ("not-a-number", TextKey.MU_UNAVAILABLE_CHARGES_NONFINITE),
        (float("nan"), TextKey.MU_UNAVAILABLE_CHARGES_NONFINITE),
        (float("inf"), TextKey.MU_UNAVAILABLE_CHARGES_NONFINITE),
    ],
)
def test_invalid_gasteiger_charges_are_null_with_diagnostic_reason(
    monkeypatch, bad_value, reason
):
    def fake_charges(mol, *args, **kwargs):
        for atom in mol.GetAtoms():
            if bad_value == "missing":
                if atom.HasProp("_GasteigerCharge"):
                    atom.ClearProp("_GasteigerCharge")
            else:
                atom.SetProp("_GasteigerCharge", str(bad_value))

    monkeypatch.setattr(polarity.AllChem, "ComputeGasteigerCharges", fake_charges)
    mu, info = dipole_debye(fresh_mol("CCO"), "en")
    assert mu is None
    assert info["applicable"] is False
    assert info["reason_key"] == reason.value
    assert info["reason"]


def test_neutral_zwitterion_keeps_dipole_and_explicit_net_charge():
    smiles = "C[N+](=O)[O-]"
    body = analyse(smiles)
    info = body["dipole"]["info"]
    computed = features(smiles, "en")

    assert body["dipole"]["value"] is not None
    assert info["applicable"] is True
    assert info["zwitterion_note"]
    assert info["formal_charge"] == 0
    assert info["local_formal_charges"] is True
    assert computed["net_formal_charge"] == 0
    assert computed["local_formal_charges"] is True
    assert GroupKey.CHARGED.value not in computed["groups"]
    assert GroupKey.NITRO.value in computed["groups"]
    assert FeatureFlag.IONIC.name not in flags_of(body)


def test_uff_fallback_keeps_one_force_field_for_the_whole_ensemble(monkeypatch):
    monkeypatch.setattr(polarity.AllChem, "MMFFHasAllMoleculeParams", lambda mol: False)
    mu, info = dipole_debye(fresh_mol("CCO"), "en")
    assert mu is not None
    assert info["applicable"] is True
    assert info["force_field"] == "UFF"
    assert "UFF" in info["optimization"]


def test_missing_mmff_parameters_are_reported_not_silently_mixed(monkeypatch):
    monkeypatch.setattr(polarity.AllChem, "MMFFHasAllMoleculeParams", lambda mol: True)
    monkeypatch.setattr(polarity.AllChem, "MMFFGetMoleculeProperties", lambda mol: None)
    mu, info = dipole_debye(fresh_mol("CCO"), "en")
    assert mu is None
    assert info["reason_key"] == TextKey.MU_UNAVAILABLE_FORCEFIELD.value


def test_nonfinite_coordinates_energies_and_charge_tolerance_are_checked():
    mol = fresh_mol("O")
    AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.ComputeGasteigerCharges(mol)
    charges = [float(atom.GetProp("_GasteigerCharge")) for atom in mol.GetAtoms()]
    conf = mol.GetConformer()
    conf.SetAtomPosition(0, Point3D(float("nan"), 0.0, 0.0))
    with pytest.raises(ValueError):
        _dipole_vector(conf, charges)
    with pytest.raises(ValueError):
        _boltzmann_weights([0.0, float("inf")])
    assert _charge_sum_tolerance(len(charges)) > 0.0


def test_alignmolconformers_uses_atom_indices_and_reduces_rmsd():
    mol = fresh_mol("CCO")
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    conf_ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=10, params=params))
    for conf_id in conf_ids:
        assert AllChem.MMFFOptimizeMolecule(mol, confId=conf_id) == 0

    def atom_index_rms(conf_id, reference):
        probe = mol.GetConformer(conf_id)
        ref = mol.GetConformer(reference)
        square_sum = 0.0
        for index in range(mol.GetNumAtoms()):
            a = probe.GetAtomPosition(index)
            b = ref.GetAtomPosition(index)
            square_sum += (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
        return math.sqrt(square_sum / mol.GetNumAtoms())

    before = [atom_index_rms(cid, conf_ids[0]) for cid in conf_ids[1:]]
    AllChem.AlignMolConformers(mol, confIds=conf_ids)
    after = [atom_index_rms(cid, conf_ids[0]) for cid in conf_ids[1:]]
    assert all(math.isfinite(value) for value in after)
    assert all(new <= old + 1e-6 for new, old in zip(after, before))


@pytest.mark.parametrize("smiles", TEST_SMILES)
def test_dielectric_constant_is_disabled_because_density_is_not_from_smiles(smiles):
    body = analyse(smiles)
    rows = params_by_key(body)
    eps = rows["eps"]

    assert eps["value"] is None
    assert eps["evidence"] == EvidenceKey.UNKNOWN.value
    assert eps["source"] == "none"
    assert "density" in eps["reason"] or "molar volume" in eps["reason"]
    assert eps["uncertainty"]

    dielectric = next(s for s in body["systems"] if s["key"] == "dielectric")
    assert dielectric["available"] is False
    assert dielectric["value"] is None


@pytest.mark.parametrize("smiles", TEST_SMILES)
def test_other_unavailable_parameters_are_null_with_reasons(smiles):
    rows = params_by_key(analyse(smiles))
    for key in ("dt", "et30", "snyder_p", "an_dn", "kt", "p0"):
        assert rows[key]["value"] is None
        assert rows[key]["evidence"] == EvidenceKey.UNKNOWN.value
        assert rows[key]["reason"]


GRADE_SEQUENCE = [
    GradeKey.NONPOLAR,
    GradeKey.SLIGHTLY_NONPOLAR,
    GradeKey.MODERATELY_NONPOLAR,
    GradeKey.LOW_POLAR,
    GradeKey.MODERATELY_POLAR,
    GradeKey.POLAR,
    GradeKey.HIGHLY_POLAR,
]


@pytest.mark.parametrize("smiles", TEST_SMILES)
def test_verdict_uses_index_and_structural_floor_on_control_molecules(smiles):
    body = analyse(smiles)
    verdict = body["verdict"]
    candidates = [GradeKey(verdict["index_grade_key"])]
    if verdict["class_floor_key"]:
        candidates.append(GradeKey(verdict["class_floor_key"]))
    expected = max(candidates, key=GRADE_SEQUENCE.index)

    assert verdict["grade_key"] == expected.value
    assert verdict["index"] is not None
    assert verdict["selected_grade_key"] is None
    assert verdict["value"] is None  # the default rational system is unavailable
    assert verdict["basis"]
    rules = body["flags"]["rule_keys"]
    assert TextKey.RULE_UNAVAILABLE_SELECTED.value in rules
    if expected.value != verdict["consensus_grade_key"]:
        assert TextKey.RULE_INDEX_FLOOR.value in rules


@pytest.mark.parametrize("smiles", ["CC(=O)O", "CO", "CCO", "O", "OCCO"])
def test_protic_solvents_are_never_classified_as_nonpolar(smiles):
    body = analyse(smiles)
    verdict = body["verdict"]
    grade = GRADE_SEQUENCE.index(GradeKey(verdict["grade_key"]))

    assert grade >= GRADE_SEQUENCE.index(GradeKey.MODERATELY_POLAR)
    assert verdict["class_floor_key"] is not None


def test_acetic_acid_grade_and_structural_class_are_explicit():
    body = analyse("CC(=O)O", lang="ru")
    verdict = body["verdict"]

    assert verdict["grade_key"] == GradeKey.MODERATELY_POLAR.value
    assert verdict["index"] is not None
    assert body["studfile"]["class_key"] == "protic_polar"
    assert "PROTIC" in body["flags"]["features"]


def test_index_replaces_overestimated_raw_mu_grade():
    # Gasteiger gives μ ≈ 5.6 D for nitromethane; the calibrated index does not
    # let that single descriptor mark the solvent "highly polar".
    body = analyse("C[N+](=O)[O-]")
    verdict = body["verdict"]

    assert verdict["consensus_grade_key"] == GradeKey.HIGHLY_POLAR.value
    assert verdict["grade_key"] == GradeKey.MODERATELY_POLAR.value


def test_aromatic_nitrogen_is_an_acceptor_and_sets_a_floor():
    body = analyse("c1ccncc1")
    verdict = body["verdict"]

    assert verdict["index"] is not None
    assert verdict["class_floor_key"] == GradeKey.LOW_POLAR.value
    assert verdict["grade_key"] == GradeKey.LOW_POLAR.value


@pytest.mark.parametrize("smiles", ["[NH4+]", "[Na+].CCO", "CCO.CO"])
def test_index_is_not_fabricated_when_mu_is_undefined(smiles):
    body = analyse(smiles)
    verdict = body["verdict"]

    assert verdict["index"] is None
    assert verdict["index_grade_key"] == GradeKey.UNAVAILABLE.value
    assert verdict["class_floor_key"] is None
    assert verdict["grade_key"] == GradeKey.UNAVAILABLE.value


def test_selected_system_availability_is_explicit_in_api():
    body = analyse("CCO", system="dipole")
    verdict = body["verdict"]

    assert verdict["selected_system"]
    assert verdict["selected_available"] is True
    assert verdict["selected_reason"] is None
    rules = body["flags"]["rule_keys"]
    assert rules[0] == TextKey.RULE_SELECTED.value
    assert TextKey.RULE_INDEX_FLOOR.value in rules

    rational = analyse("CCO")
    assert rational["verdict"]["selected_available"] is False
    assert rational["verdict"]["selected_reason"]
    assert rational["dipole"]["info"]["applicable"] is True


def test_hbd_hba_chemistry_on_control_molecules():
    expected = {
        "ClC(Cl)(Cl)Cl": "0/0",
        "ClC(Cl)Cl": "0/0",
        "ClCCl": "0/0",
        "c1ccccc1": "0/0",
        "CC(=O)C": "0/1",
        "CCO": "1/1",
        "CO": "1/1",
        "O": "1/1",
        "CC(=O)O": "1/1",  # carboxylic OH is not double-counted as acceptor
        "CC#N": "0/1",
        "C[N+](=O)[O-]": "0/2",
    }
    for smiles, value in expected.items():
        row = params_by_key(analyse(smiles))["hbd_hba"]
        assert row["value"] == value
        assert row["evidence"] == EvidenceKey.COMPUTED_DESCRIPTOR.value
        assert row["source"].startswith("RDKit")


def test_symmetry_and_dipole_ordering_are_chemically_meaningful():
    values = {s: analyse(s)["dipole"]["value"] for s in TEST_SMILES}

    assert values["ClC(Cl)(Cl)Cl"] == 0.0
    assert values["c1ccccc1"] == 0.0
    assert values["ClC(Cl)(Cl)Cl"] < values["ClC(Cl)Cl"]
    assert values["ClC(Cl)Cl"] < values["ClCCl"]
    assert values["CC(=O)C"] > 2.0
    # Gasteiger underestimates the nitrile dipole; do not turn a known charge
    # model limitation into a hard ordering assertion.
    assert values["CC#N"] > 2.0
    assert values["C[N+](=O)[O-]"] > values["CC#N"]
    assert 0.5 < values["CCO"] < values["CC(=O)C"]
    assert 0.5 < values["O"] < values["CC(=O)C"]
    assert values["CC(=O)O"] > 0.5

    assert "NO_DIPOLE" in flags_of(analyse("c1ccccc1"))
    assert "DIPOLE" in flags_of(analyse("CC(=O)C"))


def test_lewis_donor_and_acceptor_are_separate_structural_features():
    donors = {"O", "CCO", "CO", "CC(=O)C", "CC(=O)O"}
    neutral_no_lone_pair_claim = {"ClCCl", "ClC(Cl)Cl", "ClC(Cl)(Cl)Cl", "c1ccccc1"}

    for smiles in donors:
        flags = flags_of(analyse(smiles))
        assert "LEWIS_DONOR" in flags
        assert "LEWIS_ACCEPTOR" not in flags

    for smiles in neutral_no_lone_pair_claim:
        flags = flags_of(analyse(smiles))
        assert "LEWIS_DONOR" not in flags
        assert "LEWIS_ACCEPTOR" not in flags

    # A structurally electron-deficient boron centre is a Lewis acid; water is
    # only an electron-pair donor.  Two donors must not form a Lewis pair.
    acid = analyse("B(O)(O)O", solvent="O")
    assert "LEWIS_ACCEPTOR" in flags_of(acid)
    assert "lewis" in applied_of(acid)
    assert donor_acceptor_evidence(acid) == (1, 1)

    water_acetone = analyse("CC(=O)C", solvent="O")
    assert "lewis" in excluded_of(water_acetone)
    assert "lewis" not in applied_of(water_acetone)


def donor_acceptor_evidence(body):
    evidence = applied_of(body)["lewis"]["evidence"]
    return evidence["donor_solvent"], evidence["acceptor_solute"]


def test_hbond_requires_complementary_donor_and_acceptor():
    for smiles in ("CCO", "CO", "O", "CC(=O)O", "CC(=O)C"):
        assert "hbond" in applied_of(analyse(smiles))

    for smiles in ("ClC(Cl)(Cl)Cl", "ClC(Cl)Cl", "ClCCl", "c1ccccc1"):
        assert "hbond" in excluded_of(analyse(smiles))

    nonpolar = analyse("ClC(Cl)(Cl)Cl", solvent="ClC(Cl)(Cl)Cl")
    assert "hbond" in excluded_of(nonpolar)
    assert "ion_dipole" in excluded_of(nonpolar)


def test_pi_is_not_inferred_from_one_aromatic_fragment():
    assert "pi" in applied_of(analyse("c1ccccc1", solvent="c1ccccc1"))
    pi_excluded = excluded_of(analyse("c1ccccc1", solvent="O"))["pi"]
    assert "π" in pi_excluded["reason"]

    ion_pi = analyse("c1ccccc1", solvent="[NH4+]")
    assert "pi" in applied_of(ion_pi)
    assert applied_of(ion_pi)["pi"]["evidence"]["ion_pair"] == 1


def test_ion_mechanisms_require_an_ion_on_either_side():
    neutral = analyse("CCO", solvent="CCO")
    assert "ion_dipole" in excluded_of(neutral)
    assert "ion_induced" in excluded_of(neutral)
    assert "no ion" in excluded_of(neutral)["ion_dipole"]["reason"]

    for smiles, solvent in (("CCO", "[NH4+]"), ("[NH4+]", "CCO")):
        body = analyse(smiles, solvent=solvent)
        assert "ion_dipole" in applied_of(body)
        assert "ion_induced" in applied_of(body)
        evidence = applied_of(body)["ion_dipole"]["evidence"]
        assert evidence["charge_solvent"] + evidence["charge_solute"] == 1


def test_mechanism_scores_remain_explicit_structural_heuristics():
    body = analyse("CCO")
    assert body["mechanisms"]["applied"]

    for mechanism in body["mechanisms"]["applied"]:
        assert mechanism["score_type"] == "structural_heuristic"
        label = mechanism["score_type_label"].lower()
        assert "not interaction energy" in label
        assert "probability" not in label
        assert 0.0 <= mechanism["score"] <= 0.9
        assert mechanism["evidence"]
        assert mechanism["evidence_text"]

    benzene = analyse("c1ccccc1", solvent="O")
    assert "dipole_dipole" in excluded_of(benzene)
    assert "dispersion" in applied_of(benzene)
    assert applied_of(benzene)["dispersion"]["score_type"] == "structural_heuristic"


def test_esol_is_water_only_and_checks_applicability():
    for smiles in ("CC(=O)C", "CCO", "CO", "CC(=O)O"):
        sol = analyse(smiles)["solubility"]
        assert sol["available"] is True
        assert sol["medium_key"] == "water"
        assert sol["medium"].lower() == "water"
        assert "aqueous" in sol["label"].lower() or "water" in sol["label"].lower()
        assert sol["level_basis"]
        assert "selected solvent" in sol["note"]
        assert sol["logS_mol_L"] is not None
        assert sol["factors"]

    water = analyse("O")["solubility"]
    assert water["available"] is False
    assert water["logS_mol_L"] is None
    assert water["mg_per_mL"] is None
    assert water["medium_key"] == "water"
    assert "applicability" in water["reason"].lower()

    salt = analyse("[Na+].CCO")["solubility"]
    assert salt["available"] is False
    assert salt["logS_mol_L"] is None


def test_mu_null_is_explained_for_ions_and_mixtures():
    cases = {
        "[NH4+]": "ion",
        "[Na+].CCO": "mixture",
        "CCO.CO": "mixture",
    }
    for smiles, reason_fragment in cases.items():
        body = analyse(smiles)
        assert body["dipole"]["value"] is None
        assert reason_fragment in body["dipole"]["text"].lower()
        assert body["dipole"]["info"]["applicable"] is False
        assert body["dipole"]["info"]["reason"]
        assert body["dipole"]["info"]["reason_key"].startswith("polarity.mu.unavailable")

        row = params_by_key(body)["mu"]
        assert row["value"] is None
        assert row["evidence"] == EvidenceKey.UNKNOWN.value
        assert row["reason"] == body["dipole"]["info"]["reason"]
        assert body["verdict"]["grade_key"] == GradeKey.UNAVAILABLE.value
        assert body["confidence"]["level"] == "low"


def test_normalisation_from_source_is_validated_but_not_used_at_runtime():
    # Section 1.5.4 anchors are used only in this validation test, never in the API.
    assert normalise_p0(0.1, 14.0, 1.9, 31.0) < 0.01
    assert normalise_p0(10.2, 24.0, 21.9, 63.0) == pytest.approx(1.0)
    assert params_by_key(analyse("O"))["p0"]["value"] is None


def test_all_backend_translations_come_from_enum_keys():
    for lang in Lang:
        for key in TextKey:
            assert tx(lang, key) != key.value


@pytest.mark.parametrize("lang", ["ru", "en", "uk", "es"])
def test_api_and_ui_language_smoke(lang):
    systems = client.get("/polarity/api/systems", params={"lang": lang})
    assert systems.status_code == 200
    assert len(systems.json()["systems"]) == 8

    body = analyse("CCO", lang=lang)
    assert body["verdict"]["grade"]
    assert body["solubility"]["medium"]
    assert body["confidence"]["label"]

    html = client.get("/").text
    assert "tab-polarity" in html
    assert 'data-action="getPolarity"' in html
    assert 'id="polarity_out"' in html


def test_ui_contains_new_explanatory_labels_in_all_languages():
    locale_dir = Path(__file__).resolve().parents[1] / "StaticFiles/js/locales"
    for key in ("polarityUnavailableReason", "polaritySolubilityMedium", "polarityLevelBasis"):
        for lang in ("en", "ru", "uk", "es"):
            source = (locale_dir / f"{lang}.js").read_text(encoding="utf-8")
            assert source.count(f"{key}:") == 1, (lang, key)


def test_invalid_smiles_is_rejected():
    response = client.get(
        "/polarity/api/analyze",
        params={"smiles": "not_a_molecule", "lang": "en"},
    )
    assert response.status_code == 400
