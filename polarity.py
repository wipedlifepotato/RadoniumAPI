"""
Polarity and solubility computed from SMILES.

Architecture is intentionally unchanged: one router, two endpoints, enum-backed
vocabulary.  This revision fixes provenance and verdict consistency:

* direct RDKit descriptors are marked as such;
* the Gasteiger dipole is a single-force-field structural estimate; the value
  is the Boltzmann RMS magnitude over a convergence-checked conformer set,
  with the mean-of-moduli and aligned vector-average magnitude reported only
  as separate diagnostics;
* εr is disabled: liquid density/molar volume cannot be derived reliably from
  SMILES alone, so the Onsager input is unavailable;
* ET(30), Snyder P', AN/DN, Kamlet–Taft and rational P° return null because
  there is no reliable model available from SMILES alone;
* verdict is the consensus of available systems, with proticity and dipole no
  longer silently overriding it;
* mechanism scores are structural heuristics, not interaction energies.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum, IntFlag
from typing import Any, Callable, Dict, List, Optional, Tuple

from fastapi import APIRouter, HTTPException, Query
from i18n import get_text
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

router = APIRouter(prefix="/polarity")

SRC_RDKIT = "RDKit structure parsing and descriptors"
SRC_STUDFILE = (
    "Rudakov O.B., Semenew W.F., 'Sorbaty, sorbenty i eluenty', 1.5.4, "
    "https://studfile.net/preview/16568157/page:16/"
)
SRC_ESOL = "Delaney ESOL (2004), aqueous solubility, implemented with RDKit descriptors"
SRC_MODEL_DIPOLE = (
    "Gasteiger partial charges + MMFF94/UFF conformers "
    "(approximate structural estimate, implemented here)"
)
SRC_NONE = "none"

GAS_CONSTANT_KCAL = 0.0019872041
TEMPERATURE_K = 298.15
DEBYE_FACTOR = 4.803  # e·Å → D
MU_SEED = 42
MU_MAX_ITERS = 5000
MU_CONFORMERS = 10
MU_CONVERGENCE_CONFORMERS = 20
MU_CONVERGENCE_TOL_D = 0.05
MU_CONVERGENCE_REL_TOL = 0.02
CHARGE_SUM_ABS_TOL = 1e-9
CHARGE_SUM_REL_TOL = 1e-6


# ---------------------------------------------------------------------------
# Enums: all vocabulary is explicit, nothing is addressed by a bare string
# ---------------------------------------------------------------------------

class Lang(str, Enum):
    RU = "ru"
    EN = "en"
    UK = "uk"
    ES = "es"


class TextKey(str, Enum):
    GRADE_NONPOLAR = "polarity.grade.nonpolar"
    GRADE_SLIGHTLY_NONPOLAR = "polarity.grade.slightly_nonpolar"
    GRADE_MODERATELY_NONPOLAR = "polarity.grade.moderately_nonpolar"
    GRADE_LOW_POLAR = "polarity.grade.low_polar"
    GRADE_MODERATELY_POLAR = "polarity.grade.moderately_polar"
    GRADE_POLAR = "polarity.grade.polar"
    GRADE_HIGHLY_POLAR = "polarity.grade.highly_polar"
    GRADE_UNAVAILABLE = "polarity.grade.unavailable"

    SYSTEM_RATIONAL = "polarity.system.rational"
    SYSTEM_DIPOLE = "polarity.system.dipole"
    SYSTEM_DIELECTRIC = "polarity.system.dielectric"
    SYSTEM_HANSEN = "polarity.system.hansen"
    SYSTEM_REICHARDT = "polarity.system.reichardt"
    SYSTEM_SNYDER = "polarity.system.snyder"
    SYSTEM_KAMLET_TAFT = "polarity.system.kamlet_taft"
    SYSTEM_GUTMANN = "polarity.system.gutmann"

    BASIS_RATIONAL = "polarity.basis.rational"
    BASIS_DIPOLE = "polarity.basis.dipole"
    BASIS_DIELECTRIC = "polarity.basis.dielectric"
    BASIS_HANSEN = "polarity.basis.hansen"
    BASIS_REICHARDT = "polarity.basis.reichardt"
    BASIS_SNYDER = "polarity.basis.snyder"
    BASIS_KAMLET_TAFT = "polarity.basis.kamlet_taft"
    BASIS_GUTMANN = "polarity.basis.gutmann"

    CLASS_APROTIC_NONPOLAR = "polarity.class.aprotic_nonpolar"
    CLASS_APROTIC_LOW_POLAR = "polarity.class.aprotic_low_polar"
    CLASS_APROTIC_POLAR = "polarity.class.aprotic_polar"
    CLASS_PROTIC_POLAR = "polarity.class.protic_polar"
    PROTIC = "polarity.protic"
    APROTIC = "polarity.aprotic"

    MECH_DISPERSION = "polarity.mech.dispersion"
    MECH_DIPOLE_DIPOLE = "polarity.mech.dipole_dipole"
    MECH_HBOND = "polarity.mech.hbond"
    MECH_ION_DIPOLE = "polarity.mech.ion_dipole"
    MECH_ION_INDUCED = "polarity.mech.ion_induced"
    MECH_PI = "polarity.mech.pi"
    MECH_LEWIS = "polarity.mech.lewis"

    EXCL_DIPOLE = "polarity.excl.dipole"
    EXCL_HBOND = "polarity.excl.hbond"
    EXCL_CHARGED = "polarity.excl.charged"
    EXCL_PI = "polarity.excl.pi"
    EXCL_LEWIS = "polarity.excl.lewis"

    STRENGTH_WEAK = "polarity.strength.weak"
    STRENGTH_MODERATE = "polarity.strength.moderate"
    STRENGTH_STRONG = "polarity.strength.strong"

    LEVEL_EXCELLENT = "polarity.level.excellent"
    LEVEL_GOOD = "polarity.level.good"
    LEVEL_MODERATE = "polarity.level.moderate"
    LEVEL_LIMITED = "polarity.level.limited"
    LEVEL_POOR = "polarity.level.poor"

    CONFIDENCE_HIGH = "polarity.confidence.high"
    CONFIDENCE_MEDIUM = "polarity.confidence.medium"
    CONFIDENCE_LOW = "polarity.confidence.low"

    NOTE_CLASS = "polarity.note.class"
    NOTE_ESTIMATES = "polarity.note.estimates"
    NOTE_TEMPERATURE = "polarity.note.temperature"
    DIPOLE_YES = "polarity.dipole.yes"
    DIPOLE_NO = "polarity.dipole.no"
    INVALID_SMILES = "polarity.invalid_smiles"
    UNKNOWN_SYSTEM = "polarity.unknown_system"
    CONTRADICTION = "polarity.contradiction"
    SOLUBILITY_TITLE = "polarity.solubility"

    FACTOR_LOGP = "polarity.factor.logp"
    FACTOR_MW = "polarity.factor.mw"
    FACTOR_TPSA = "polarity.factor.tpsa"
    FACTOR_HBDHBA = "polarity.factor.hbdhba"
    FACTOR_CHARGE = "polarity.factor.charge"
    FACTOR_AROMATIC = "polarity.factor.aromatic"
    FACTOR_ROT = "polarity.factor.rot"
    FACTOR_ION_VALUE = "polarity.factor.ion_value"

    PARAM_MU = "polarity.param.mu"
    PARAM_EPS = "polarity.param.eps"
    PARAM_DT = "polarity.param.dt"
    PARAM_ET30 = "polarity.param.et30"
    PARAM_SNYDER_P = "polarity.param.snyder_p"
    PARAM_AN_DN = "polarity.param.an_dn"
    PARAM_KT = "polarity.param.kt"
    PARAM_HBD_HBA = "polarity.param.hbd_hba"
    PARAM_P0 = "polarity.param.p0"

    EVIDENCE_COMPUTED_DESCRIPTOR = "polarity.evidence.computed_descriptor"
    EVIDENCE_MODEL_PREDICTION = "polarity.evidence.model_prediction"
    EVIDENCE_UNKNOWN = "polarity.evidence.unknown"
    SCORE_TYPE_STRUCTURAL = "polarity.score_type.structural_heuristic"

    METHOD_RDKIT = "polarity.method.rdkit_descriptor"
    METHOD_DIPOLE = "polarity.method.dipole"
    METHOD_ONSAGER = "polarity.method.onsager"
    METHOD_ESOL = "polarity.method.esol"
    METHOD_NONE = "polarity.method.none"
    UNKNOWN_NO_MODEL = "polarity.unknown.no_model"
    UNKNOWN_NO_DENSITY = "polarity.unknown.no_density"
    UNKNOWN_ESOL_APPLICABILITY = "polarity.unknown.esol_applicability"
    UNCERTAINTY_MODEL = "polarity.uncertainty.model"
    UNCERTAINTY_DESCRIPTOR = "polarity.uncertainty.descriptor"
    APPLICABILITY_ORGANIC = "polarity.applicability.organic"
    APPLICABILITY_STRUCTURAL = "polarity.applicability.structural"
    SYSTEM_UNAVAILABLE = "polarity.system.unavailable"
    VERDICT_BASIS_CONSENSUS = "polarity.verdict.basis_consensus"
    INDEX = "polarity.index"
    INDEX_GRADE = "polarity.index_grade"
    CLASS_FLOOR = "polarity.class_floor"
    RULE_INDEX_FLOOR = "polarity.rule.index_floor"

    CONFIDENCE_FACTOR_DATA = "polarity.confidence.factor_data"
    CONFIDENCE_FACTOR_SYSTEMS = "polarity.confidence.factor_systems"
    CONFIDENCE_FACTOR_EXPERIMENTAL = "polarity.confidence.factor_experimental"
    CONFIDENCE_FACTOR_APPLICABILITY = "polarity.confidence.factor_applicability"
    CONFIDENCE_FACTOR_SELECTED = "polarity.confidence.factor_selected"
    SELECTED_AVAILABLE = "polarity.selected.available"

    MECH_EVIDENCE_HBOND = "polarity.mech_evidence.hbond"
    MECH_EVIDENCE_DIPOLE = "polarity.mech_evidence.dipole"
    MECH_EVIDENCE_DISPERSION = "polarity.mech_evidence.dispersion"
    MECH_EVIDENCE_LEWIS = "polarity.mech_evidence.lewis"
    MECH_EVIDENCE_PI = "polarity.mech_evidence.pi"
    MECH_EVIDENCE_ION = "polarity.mech_evidence.ion"
    MECH_EVIDENCE_ION_DIPOLE = "polarity.mech_evidence.ion_dipole"
    MECH_EVIDENCE_ION_INDUCED = "polarity.mech_evidence.ion_induced"

    MU_INFO_LIMITATION = "polarity.mu_info.limitation"
    MU_INFO_AVERAGING = "polarity.mu_info.averaging"
    MU_INFO_ZWITTERION = "polarity.mu_info.zwitterion"
    MU_UNAVAILABLE_FRAGMENT = "polarity.mu.unavailable.fragment"
    MU_UNAVAILABLE_ION = "polarity.mu.unavailable.ion"
    MU_UNAVAILABLE_RADICAL = "polarity.mu.unavailable.radical"
    MU_UNAVAILABLE_ELEMENTS = "polarity.mu.unavailable.elements"
    MU_UNAVAILABLE_FORCEFIELD = "polarity.mu.unavailable.forcefield"
    MU_UNAVAILABLE_EMBEDDING = "polarity.mu.unavailable.embedding"
    MU_UNAVAILABLE_OPTIMIZATION = "polarity.mu.unavailable.optimization"
    MU_UNAVAILABLE_ALIGNMENT = "polarity.mu.unavailable.alignment"
    MU_UNAVAILABLE_CHARGES = "polarity.mu.unavailable.charges"
    MU_UNAVAILABLE_CHARGES_MISSING = "polarity.mu.unavailable.charges_missing"
    MU_UNAVAILABLE_CHARGES_NONFINITE = "polarity.mu.unavailable.charges_nonfinite"
    MU_UNAVAILABLE_COORDINATES = "polarity.mu.unavailable.coordinates"
    MU_UNAVAILABLE_ENERGY = "polarity.mu.unavailable.energy"
    MU_UNAVAILABLE_CONVERGENCE = "polarity.mu.unavailable.convergence"
    MU_UNAVAILABLE_RESULT = "polarity.mu.unavailable.result"

    SOLUBILITY_MEDIUM_WATER = "polarity.solubility.medium_water"
    SOLUBILITY_WATER_NOTE = "polarity.solubility.water_note"
    SOLUBILITY_LEVEL_NOTE = "polarity.solubility.level_note"

    RULE_SELECTED = "polarity.rule.selected"
    RULE_CONSENSUS = "polarity.rule.consensus"
    RULE_UNAVAILABLE_SELECTED = "polarity.rule.unavailable_selected"


class SystemKey(str, Enum):
    RATIONAL = "rational"
    DIPOLE = "dipole"
    DIELECTRIC = "dielectric"
    HANSEN = "hansen"
    REICHARDT = "reichardt"
    SNYDER = "snyder"
    KAMLET_TAFT = "kamlet_taft"
    GUTMANN = "gutmann"


class GradeKey(str, Enum):
    NONPOLAR = "nonpolar"
    SLIGHTLY_NONPOLAR = "slightly_nonpolar"
    MODERATELY_NONPOLAR = "moderately_nonpolar"
    LOW_POLAR = "low_polar"
    MODERATELY_POLAR = "moderately_polar"
    POLAR = "polar"
    HIGHLY_POLAR = "highly_polar"
    UNAVAILABLE = "unavailable"


class StructuralClassKey(str, Enum):
    APROTIC_NONPOLAR = "aprotic_nonpolar"
    APROTIC_LOW_POLAR = "aprotic_low_polar"
    APROTIC_POLAR = "aprotic_polar"
    PROTIC_POLAR = "protic_polar"


class GroupKey(str, Enum):
    ALKYL = "alkyl"
    AROMATIC = "aromatic"
    HALOGEN = "halogen"
    CARBONYL = "carbonyl"
    ETHER = "ether"
    HYDROXYL = "hydroxyl"
    AMINE = "amine"
    NITRILE = "nitrile"
    NITRO = "nitro"
    SULFONYL = "sulfonyl"
    SULFOXIDE = "sulfoxide"
    CHARGED = "charged"
    NONE = "none"


class MechanismKey(str, Enum):
    DISPERSION = "dispersion"
    DIPOLE_DIPOLE = "dipole_dipole"
    HBOND = "hbond"
    ION_DIPOLE = "ion_dipole"
    ION_INDUCED = "ion_induced"
    PI = "pi"
    LEWIS = "lewis"


class ExclusionKey(str, Enum):
    DIPOLE = "dipole"
    HBOND = "hbond"
    CHARGED = "charged"
    PI = "pi"
    LEWIS = "lewis"


class StrengthKey(str, Enum):
    WEAK = "weak"
    MODERATE = "moderate"
    STRONG = "strong"


class SolubilityLevel(str, Enum):
    EXCELLENT = "excellent"
    GOOD = "good"
    MODERATE = "moderate_level"
    LIMITED = "limited"
    POOR = "poor"


class ConfidenceKey(str, Enum):
    HIGH = "high"
    MEDIUM = "medium"
    LOW = "low"


class EvidenceKey(str, Enum):
    COMPUTED_DESCRIPTOR = "computed_descriptor"
    MODEL_PREDICTION = "model_prediction"
    UNKNOWN = "unknown"


class ScoreTypeKey(str, Enum):
    STRUCTURAL_HEURISTIC = "structural_heuristic"


class FeatureFlag(IntFlag):
    """Structural/physical predicates. Combine with ``|``, test with ``&``."""

    NONE = 0
    DIPOLE = 1 << 0
    NO_DIPOLE = 1 << 1
    IONIC = 1 << 2
    NEUTRAL = 1 << 3
    PROTIC = 1 << 4
    APROTIC = 1 << 5
    HBD = 1 << 6
    HBA = 1 << 7
    AROMATIC = 1 << 8
    HALOGEN = 1 << 9
    ETHER = 1 << 10
    CARBONYL = 1 << 11
    SULFOXIDE = 1 << 12
    SULFONYL = 1 << 13
    NITRO = 1 << 14
    NITRILE = 1 << 15
    ALKYL = 1 << 16
    LEWIS_DONOR = 1 << 17
    LEWIS_ACCEPTOR = 1 << 18


class PolarityFlag(IntFlag):
    """Grade votes from available systems. Combine with ``|``, test with ``&``."""

    NONPOLAR = 1 << 0
    SLIGHTLY_NONPOLAR = 1 << 1
    MODERATELY_NONPOLAR = 1 << 2
    LOW_POLAR = 1 << 3
    MODERATELY_POLAR = 1 << 4
    POLAR = 1 << 5
    HIGHLY_POLAR = 1 << 6


POLAR_GROUP = (
    PolarityFlag.LOW_POLAR
    | PolarityFlag.MODERATELY_POLAR
    | PolarityFlag.POLAR
    | PolarityFlag.HIGHLY_POLAR
)
NONPOLAR_GROUP = (
    PolarityFlag.NONPOLAR
    | PolarityFlag.SLIGHTLY_NONPOLAR
    | PolarityFlag.MODERATELY_NONPOLAR
)
POLAR_SOLVENT_FEATURES = (
    FeatureFlag.DIPOLE
    | FeatureFlag.CARBONYL
    | FeatureFlag.SULFOXIDE
    | FeatureFlag.SULFONYL
    | FeatureFlag.NITRO
    | FeatureFlag.NITRILE
    | FeatureFlag.ETHER
)
GRADE_ORDER: Tuple[GradeKey, ...] = (
    GradeKey.NONPOLAR,
    GradeKey.SLIGHTLY_NONPOLAR,
    GradeKey.MODERATELY_NONPOLAR,
    GradeKey.LOW_POLAR,
    GradeKey.MODERATELY_POLAR,
    GradeKey.POLAR,
    GradeKey.HIGHLY_POLAR,
)

GRADE_TEXT: Dict[GradeKey, TextKey] = {
    GradeKey.NONPOLAR: TextKey.GRADE_NONPOLAR,
    GradeKey.SLIGHTLY_NONPOLAR: TextKey.GRADE_SLIGHTLY_NONPOLAR,
    GradeKey.MODERATELY_NONPOLAR: TextKey.GRADE_MODERATELY_NONPOLAR,
    GradeKey.LOW_POLAR: TextKey.GRADE_LOW_POLAR,
    GradeKey.MODERATELY_POLAR: TextKey.GRADE_MODERATELY_POLAR,
    GradeKey.POLAR: TextKey.GRADE_POLAR,
    GradeKey.HIGHLY_POLAR: TextKey.GRADE_HIGHLY_POLAR,
    GradeKey.UNAVAILABLE: TextKey.GRADE_UNAVAILABLE,
}

GRADE_FLAG: Dict[GradeKey, PolarityFlag] = {
    GradeKey.NONPOLAR: PolarityFlag.NONPOLAR,
    GradeKey.SLIGHTLY_NONPOLAR: PolarityFlag.SLIGHTLY_NONPOLAR,
    GradeKey.MODERATELY_NONPOLAR: PolarityFlag.MODERATELY_NONPOLAR,
    GradeKey.LOW_POLAR: PolarityFlag.LOW_POLAR,
    GradeKey.MODERATELY_POLAR: PolarityFlag.MODERATELY_POLAR,
    GradeKey.POLAR: PolarityFlag.POLAR,
    GradeKey.HIGHLY_POLAR: PolarityFlag.HIGHLY_POLAR,
}

SYSTEM_TEXT: Dict[SystemKey, TextKey] = {
    SystemKey.RATIONAL: TextKey.SYSTEM_RATIONAL,
    SystemKey.DIPOLE: TextKey.SYSTEM_DIPOLE,
    SystemKey.DIELECTRIC: TextKey.SYSTEM_DIELECTRIC,
    SystemKey.HANSEN: TextKey.SYSTEM_HANSEN,
    SystemKey.REICHARDT: TextKey.SYSTEM_REICHARDT,
    SystemKey.SNYDER: TextKey.SYSTEM_SNYDER,
    SystemKey.KAMLET_TAFT: TextKey.SYSTEM_KAMLET_TAFT,
    SystemKey.GUTMANN: TextKey.SYSTEM_GUTMANN,
}

SYSTEM_BASIS: Dict[SystemKey, TextKey] = {
    SystemKey.RATIONAL: TextKey.BASIS_RATIONAL,
    SystemKey.DIPOLE: TextKey.BASIS_DIPOLE,
    SystemKey.DIELECTRIC: TextKey.BASIS_DIELECTRIC,
    SystemKey.HANSEN: TextKey.BASIS_HANSEN,
    SystemKey.REICHARDT: TextKey.BASIS_REICHARDT,
    SystemKey.SNYDER: TextKey.BASIS_SNYDER,
    SystemKey.KAMLET_TAFT: TextKey.BASIS_KAMLET_TAFT,
    SystemKey.GUTMANN: TextKey.BASIS_GUTMANN,
}

STRUCT_TEXT: Dict[StructuralClassKey, TextKey] = {
    StructuralClassKey.APROTIC_NONPOLAR: TextKey.CLASS_APROTIC_NONPOLAR,
    StructuralClassKey.APROTIC_LOW_POLAR: TextKey.CLASS_APROTIC_LOW_POLAR,
    StructuralClassKey.APROTIC_POLAR: TextKey.CLASS_APROTIC_POLAR,
    StructuralClassKey.PROTIC_POLAR: TextKey.CLASS_PROTIC_POLAR,
}

MECH_TEXT: Dict[MechanismKey, TextKey] = {
    MechanismKey.DISPERSION: TextKey.MECH_DISPERSION,
    MechanismKey.DIPOLE_DIPOLE: TextKey.MECH_DIPOLE_DIPOLE,
    MechanismKey.HBOND: TextKey.MECH_HBOND,
    MechanismKey.ION_DIPOLE: TextKey.MECH_ION_DIPOLE,
    MechanismKey.ION_INDUCED: TextKey.MECH_ION_INDUCED,
    MechanismKey.PI: TextKey.MECH_PI,
    MechanismKey.LEWIS: TextKey.MECH_LEWIS,
}

MECH_EVIDENCE_TEXT: Dict[MechanismKey, TextKey] = {
    MechanismKey.DISPERSION: TextKey.MECH_EVIDENCE_DISPERSION,
    MechanismKey.DIPOLE_DIPOLE: TextKey.MECH_EVIDENCE_DIPOLE,
    MechanismKey.HBOND: TextKey.MECH_EVIDENCE_HBOND,
    MechanismKey.ION_DIPOLE: TextKey.MECH_EVIDENCE_ION_DIPOLE,
    MechanismKey.ION_INDUCED: TextKey.MECH_EVIDENCE_ION_INDUCED,
    MechanismKey.PI: TextKey.MECH_EVIDENCE_PI,
    MechanismKey.LEWIS: TextKey.MECH_EVIDENCE_LEWIS,
}

MECH_EXCLUSION: Dict[MechanismKey, ExclusionKey] = {
    MechanismKey.DIPOLE_DIPOLE: ExclusionKey.DIPOLE,
    MechanismKey.HBOND: ExclusionKey.HBOND,
    MechanismKey.ION_DIPOLE: ExclusionKey.CHARGED,
    MechanismKey.ION_INDUCED: ExclusionKey.CHARGED,
    MechanismKey.PI: ExclusionKey.PI,
    MechanismKey.LEWIS: ExclusionKey.LEWIS,
}

STRENGTH_TEXT: Dict[StrengthKey, TextKey] = {
    StrengthKey.WEAK: TextKey.STRENGTH_WEAK,
    StrengthKey.MODERATE: TextKey.STRENGTH_MODERATE,
    StrengthKey.STRONG: TextKey.STRENGTH_STRONG,
}

LEVEL_TEXT: Dict[SolubilityLevel, TextKey] = {
    SolubilityLevel.EXCELLENT: TextKey.LEVEL_EXCELLENT,
    SolubilityLevel.GOOD: TextKey.LEVEL_GOOD,
    SolubilityLevel.MODERATE: TextKey.LEVEL_MODERATE,
    SolubilityLevel.LIMITED: TextKey.LEVEL_LIMITED,
    SolubilityLevel.POOR: TextKey.LEVEL_POOR,
}

CONFIDENCE_TEXT: Dict[ConfidenceKey, TextKey] = {
    ConfidenceKey.HIGH: TextKey.CONFIDENCE_HIGH,
    ConfidenceKey.MEDIUM: TextKey.CONFIDENCE_MEDIUM,
    ConfidenceKey.LOW: TextKey.CONFIDENCE_LOW,
}

EVIDENCE_TEXT: Dict[EvidenceKey, TextKey] = {
    EvidenceKey.COMPUTED_DESCRIPTOR: TextKey.EVIDENCE_COMPUTED_DESCRIPTOR,
    EvidenceKey.MODEL_PREDICTION: TextKey.EVIDENCE_MODEL_PREDICTION,
    EvidenceKey.UNKNOWN: TextKey.EVIDENCE_UNKNOWN,
}

PARAM_TEXT: Dict[str, TextKey] = {
    "mu": TextKey.PARAM_MU,
    "eps": TextKey.PARAM_EPS,
    "dt": TextKey.PARAM_DT,
    "et30": TextKey.PARAM_ET30,
    "snyder_p": TextKey.PARAM_SNYDER_P,
    "an_dn": TextKey.PARAM_AN_DN,
    "kt": TextKey.PARAM_KT,
    "hbd_hba": TextKey.PARAM_HBD_HBA,
    "p0": TextKey.PARAM_P0,
}

FACTOR_TEXT: Dict[str, TextKey] = {
    "logp": TextKey.FACTOR_LOGP,
    "mw": TextKey.FACTOR_MW,
    "tpsa": TextKey.FACTOR_TPSA,
    "hbdhba": TextKey.FACTOR_HBDHBA,
    "charge": TextKey.FACTOR_CHARGE,
    "aromatic": TextKey.FACTOR_AROMATIC,
    "rot": TextKey.FACTOR_ROT,
}

EXCLUSION_TEXT: Dict[ExclusionKey, TextKey] = {
    ExclusionKey.DIPOLE: TextKey.EXCL_DIPOLE,
    ExclusionKey.HBOND: TextKey.EXCL_HBOND,
    ExclusionKey.CHARGED: TextKey.EXCL_CHARGED,
    ExclusionKey.PI: TextKey.EXCL_PI,
    ExclusionKey.LEWIS: TextKey.EXCL_LEWIS,
}

MU_REASON_TEXT: Dict[str, TextKey] = {
    member.value: member
    for member in TextKey
    if member.name.startswith("MU_UNAVAILABLE_")
}


def as_lang(value: str | Lang) -> Lang:
    if isinstance(value, Lang):
        return value
    try:
        return Lang(value)
    except ValueError:
        return Lang.EN


def tx(lang: str | Lang, key: TextKey, **kwargs: Any) -> str:
    """Translate an enum key; the key itself is never assembled from text."""
    return get_text(key.value, as_lang(lang).value, **kwargs)


def flag_names(flag: IntFlag) -> List[str]:
    return [member.name for member in type(flag) if member.value and flag & member]


# ---------------------------------------------------------------------------
# Thresholds and RDKit structure parsing
# ---------------------------------------------------------------------------

THRESHOLDS: Dict[SystemKey, Tuple[float, ...]] = {
    SystemKey.RATIONAL: (0.05, 0.12, 0.20, 0.30, 0.40, 0.70, math.inf),
    SystemKey.DIPOLE: (0.3, 1.0, 1.5, 2.0, 3.0, 4.5, math.inf),
    SystemKey.DIELECTRIC: (2.0, 4.0, 8.0, 20.0, 40.0, 70.0, math.inf),
    SystemKey.HANSEN: (15.0, 18.0, 20.0, 23.0, 30.0, 45.0, math.inf),
    SystemKey.REICHARDT: (32.0, 36.0, 40.0, 45.0, 55.0, 62.0, math.inf),
    SystemKey.SNYDER: (0.5, 2.0, 3.5, 5.0, 7.0, 9.5, math.inf),
    SystemKey.KAMLET_TAFT: (0.05, 0.25, 0.45, 0.65, 0.85, 1.0, math.inf),
    SystemKey.GUTMANN: (5.0, 15.0, 25.0, 35.0, 50.0, 70.0, math.inf),
}

# Numeric structural heuristic calibrated against common solvents/solutes.
# It supplements, never replaces, the computed μ and never fabricates εr/P'.
POLARITY_INDEX_BANDS: Tuple[float, ...] = (0.08, 0.18, 0.30, 0.45, 0.60, 0.78)
# Sum of weights is 0.90.  "ionic" was removed because a net charge makes μ
# unavailable and this index returns None; "hydrophilic" was removed because it
# duplicated negative_logp.  Weights are not renormalised and bands are fixed.
POLARITY_INDEX_WEIGHTS: Dict[str, float] = {
    "mu": 0.22,
    "tpsa": 0.07,
    "hbd": 0.06,
    "hba": 0.12,
    "polar_group": 0.18,
    "aromatic_acceptor": 0.03,
    "negative_logp": 0.22,
}
POLAR_GROUP_KEYS = frozenset(
    {"carbonyl", "nitrile", "nitro", "sulfoxide", "sulfonyl"}
)

SYSTEM_VALUE_FIELD: Dict[SystemKey, str] = {
    SystemKey.RATIONAL: "p0",
    SystemKey.DIPOLE: "mu",
    SystemKey.DIELECTRIC: "eps",
    SystemKey.HANSEN: "dt",
    SystemKey.REICHARDT: "et30",
    SystemKey.SNYDER: "snyder_p",
    SystemKey.KAMLET_TAFT: "pi_star",
    SystemKey.GUTMANN: "gutmann",
}

SMARTS_GROUPS: Tuple[Tuple[GroupKey, str], ...] = (
    (GroupKey.ALKYL, "[CX4]-[CX4]"),
    (GroupKey.AROMATIC, "[a]"),
    (GroupKey.HALOGEN, "[F,Cl,Br,I]"),
    # Anchor on the carbonyl carbon itself: one match per C=O.  The old form
    # [#6][CX3](=O)[#6,#8] missed aldehydes and amides (C(=O)N/H), and a form
    # starting with a neighbour would count one group once per neighbour.
    (GroupKey.CARBONYL, "[CX3](=O)"),
    (GroupKey.ETHER, "[CX3,CX4][OX2][CX4]"),
    (GroupKey.HYDROXYL, "[OX2H]"),
    (GroupKey.AMINE, "[NX3;H1,H2,H3;!$(N=*)]"),
    (GroupKey.NITRILE, "[CX2]#[NX1]"),
    (GroupKey.NITRO, "[NX3](=O)[OX1-]"),
    (GroupKey.SULFONYL, "[SX4](=O)(=O)"),
    (GroupKey.SULFOXIDE, "[SX3](=O)"),
)

GROUP_FLAG: Dict[GroupKey, FeatureFlag] = {
    GroupKey.AROMATIC: FeatureFlag.AROMATIC,
    GroupKey.HALOGEN: FeatureFlag.HALOGEN,
    GroupKey.ETHER: FeatureFlag.ETHER,
    GroupKey.CARBONYL: FeatureFlag.CARBONYL,
    GroupKey.SULFOXIDE: FeatureFlag.SULFOXIDE,
    GroupKey.SULFONYL: FeatureFlag.SULFONYL,
    GroupKey.NITRO: FeatureFlag.NITRO,
    GroupKey.NITRILE: FeatureFlag.NITRILE,
    GroupKey.ALKYL: FeatureFlag.ALKYL,
}

# The carboxylic OH oxygen is a very weak acceptor because of resonance.
# Excluding it makes acetic acid HBD/HBA = 1/1 instead of 1/2.  Aromatic
# pyridine-type N (lowercase n) is included; pyrrole-type [nH] is not.
DONOR_SMARTS = Chem.MolFromSmarts("[O,N;H1,H2,H3,H4]")
ACCEPTOR_SMARTS = Chem.MolFromSmarts(
    "[O,N,S,n;!$([O,N,S,n](=O)[O,N,S]);!$([N+,n+]);"
    "!$([OX2H][CX3](=O));!$([nH])]"
)

# Lewis basicity: a neutral lone-pair donor.  The same exclusions as HBA avoid
# treating nitro oxygens, cations and the carboxylic OH oxygen as strong donors.
LEWIS_DONOR_SMARTS = ACCEPTOR_SMARTS
# Lewis acidity is restricted to structurally electron-deficient centres.
# Neutral alcohols, ethers, ketones, carboxylic acids and organic halides are
# deliberately not classified as Lewis acids here.
LEWIS_ACCEPTOR_SMARTS = Chem.MolFromSmarts(
    "[B,Al,Ga,In,Sn,Ti,Zn,Mg,Ca,Fe,Co,Ni,Cu]"
)
ESOL_ELEMENTS = frozenset({1, 6, 7, 8, 9, 15, 16, 17, 35, 53})


def parse(smiles: str, lang: str | Lang) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise HTTPException(status_code=400, detail=tx(lang, TextKey.INVALID_SMILES))
    return mol


def groups_of(mol: Chem.Mol) -> List[GroupKey]:
    found = [
        key for key, smarts in SMARTS_GROUPS
        if mol.HasSubstructMatch(Chem.MolFromSmarts(smarts))
    ]
    # A zwitterionic resonance form is not a charged molecule: only the net
    # formal charge determines the origin-dependent dipole problem.
    if Chem.GetFormalCharge(mol) != 0:
        found.append(GroupKey.CHARGED)
    return found or [GroupKey.NONE]


def hbd_hba(mol_with_h: Chem.Mol) -> Tuple[int, int]:
    return (
        len(mol_with_h.GetSubstructMatches(DONOR_SMARTS)),
        len(mol_with_h.GetSubstructMatches(ACCEPTOR_SMARTS)),
    )


def _charge_sum_tolerance(n_atoms: int) -> float:
    """Double-precision accumulation error for a sum of partial charges."""
    return CHARGE_SUM_ABS_TOL + CHARGE_SUM_REL_TOL * math.sqrt(max(1, n_atoms))


def _dipole_vector(
    conf: Any, charges: List[float], origin: Optional[Tuple[float, float, float]] = None
) -> Tuple[float, float, float]:
    """Dipole vector in e·Å, using the unweighted centroid as internal origin.

    For a neutral molecule the result is invariant to a translation of the
    coordinate system; subtracting the centroid only reduces cancellation.
    """
    if not charges:
        return (0.0, 0.0, 0.0)
    if origin is None:
        sx = sy = sz = 0.0
        for index in range(len(charges)):
            pos = conf.GetAtomPosition(index)
            sx += pos.x
            sy += pos.y
            sz += pos.z
        origin = (sx / len(charges), sy / len(charges), sz / len(charges))
    if not all(math.isfinite(value) for value in origin):
        raise ValueError("non-finite coordinate")
    x = y = z = 0.0
    for index, charge in enumerate(charges):
        pos = conf.GetAtomPosition(index)
        if not all(math.isfinite(value) for value in (pos.x, pos.y, pos.z)):
            raise ValueError("non-finite coordinate")
        x += charge * (pos.x - origin[0])
        y += charge * (pos.y - origin[1])
        z += charge * (pos.z - origin[2])
    return (x, y, z)


def _boltzmann_weights(energies: List[float]) -> List[float]:
    """Normalised Boltzmann weights; all energies must come from one field."""
    if not energies or not all(math.isfinite(value) for value in energies):
        raise ValueError("non-finite energy")
    minimum = min(energies)
    raw = [
        math.exp(-(energy - minimum) / (GAS_CONSTANT_KCAL * TEMPERATURE_K))
        for energy in energies
    ]
    total = math.fsum(raw)
    if not math.isfinite(total) or total <= 0.0:
        raise ValueError("invalid Boltzmann sum")
    return [value / total for value in raw]


def dipole_debye(
    mol_with_h: Chem.Mol, lang: str | Lang
) -> Tuple[Optional[float], Dict[str, Any]]:
    """Approximate structural dipole of a neutral molecule from SMILES.

    Three different quantities are kept separate in ``mu_info``:

    ``mean_modulus``
        Boltzmann average of individual magnitudes, ``⟨|μᵢ|⟩``.
    ``modulus_of_mean_vector``
        ``|Σᵢ wᵢ μᵢ|`` in one atom-mapped frame.  It is reported only for
        comparison because it cancels for an isotropic conformer ensemble.
    the returned value
        Boltzmann RMS magnitude ``sqrt(⟨|μᵢ|²⟩)``, chosen here as the
        orientation-independent magnitude of a gas-phase conformer ensemble.

    Coordinates are Å and partial charges are e, so the conversion factor is
    4.803 e·Å → D.  This is a charge-model estimate with force-field geometries,
    not an experimental value and not a quantum-chemical prediction.  Only
    neutral, single-component, closed-shell organic molecules are accepted: an
    ion has an origin-dependent dipole and a mixture has no unique molecular
    dipole.  Neutral zwitterionic/resonance forms are deliberately retained.
    """
    def fail(
        reason: TextKey, conformers: int = 0, **details: Any
    ) -> Tuple[None, Dict[str, Any]]:
        info: Dict[str, Any] = {
            "applicable": False,
            "conformers": conformers,
            "reason_key": reason.value,
            "reason": tx(lang, reason),
        }
        info.update(details)
        return None, info

    net_formal_charge = Chem.GetFormalCharge(mol_with_h)
    local_formal_charges = any(
        atom.GetFormalCharge() != 0 for atom in mol_with_h.GetAtoms()
    )
    if len(Chem.GetMolFrags(mol_with_h)) > 1:
        return fail(TextKey.MU_UNAVAILABLE_FRAGMENT)
    if net_formal_charge != 0:
        return fail(TextKey.MU_UNAVAILABLE_ION, formal_charge=net_formal_charge)
    if Descriptors.NumRadicalElectrons(mol_with_h) > 0:
        return fail(TextKey.MU_UNAVAILABLE_RADICAL)
    elements = {atom.GetAtomicNum() for atom in mol_with_h.GetAtoms()}
    if not elements <= ESOL_ELEMENTS:
        return fail(TextKey.MU_UNAVAILABLE_ELEMENTS)

    # Charges depend on topology only, so validate them before generating
    # geometries.  A missing or non-finite charge must never become zero.
    try:
        AllChem.ComputeGasteigerCharges(mol_with_h)
    except Exception:
        return fail(TextKey.MU_UNAVAILABLE_CHARGES)
    charges: List[float] = []
    for atom in mol_with_h.GetAtoms():
        if not atom.HasProp("_GasteigerCharge"):
            return fail(TextKey.MU_UNAVAILABLE_CHARGES_MISSING)
        try:
            value = float(atom.GetProp("_GasteigerCharge"))
        except (TypeError, ValueError):
            return fail(TextKey.MU_UNAVAILABLE_CHARGES_NONFINITE)
        if not math.isfinite(value):
            return fail(TextKey.MU_UNAVAILABLE_CHARGES_NONFINITE)
        charges.append(value)

    charge_sum = math.fsum(charges)
    tolerance = _charge_sum_tolerance(len(charges))
    # The sum must match the molecular formal charge, not an arbitrary 0.02.
    if abs(charge_sum - net_formal_charge) > tolerance:
        return fail(
            TextKey.MU_UNAVAILABLE_CHARGES,
            charge_sum=charge_sum,
            formal_charge=net_formal_charge,
            tolerance=tolerance,
        )

    params = AllChem.ETKDGv3()
    params.randomSeed = MU_SEED
    params.numThreads = 1
    try:
        conf_ids = list(
            AllChem.EmbedMultipleConfs(
                mol_with_h, numConfs=MU_CONVERGENCE_CONFORMERS, params=params
            )
        )
    except Exception:
        return fail(TextKey.MU_UNAVAILABLE_EMBEDDING)
    if not conf_ids:
        try:
            conf_id = AllChem.EmbedMolecule(mol_with_h, params)
        except Exception:
            return fail(TextKey.MU_UNAVAILABLE_EMBEDDING)
        conf_ids = [conf_id] if conf_id >= 0 else []
    if not conf_ids:
        return fail(TextKey.MU_UNAVAILABLE_EMBEDDING)
    if len(conf_ids) < MU_CONVERGENCE_CONFORMERS:
        return fail(
            TextKey.MU_UNAVAILABLE_CONVERGENCE,
            len(conf_ids),
            embedded=len(conf_ids),
            required=MU_CONVERGENCE_CONFORMERS,
        )

    # One force field for all conformers: Boltzmann weights from mixed
    # Hamiltonians would be meaningless.
    try:
        use_mmff = AllChem.MMFFHasAllMoleculeParams(mol_with_h)
        force_field = "MMFF94" if use_mmff else "UFF"
        mmff_props = (
            AllChem.MMFFGetMoleculeProperties(mol_with_h) if use_mmff else None
        )
    except Exception:
        return fail(TextKey.MU_UNAVAILABLE_FORCEFIELD, len(conf_ids))
    if use_mmff and mmff_props is None:
        return fail(TextKey.MU_UNAVAILABLE_FORCEFIELD, len(conf_ids))

    energies: List[float] = []
    magnitudes: List[float] = []
    for conf_id in conf_ids:
        try:
            if use_mmff:
                status = AllChem.MMFFOptimizeMolecule(
                    mol_with_h, confId=conf_id, maxIters=MU_MAX_ITERS
                )
                field = AllChem.MMFFGetMoleculeForceField(
                    mol_with_h, mmff_props, confId=conf_id
                )
            else:
                status = AllChem.UFFOptimizeMolecule(
                    mol_with_h, confId=conf_id, maxIters=MU_MAX_ITERS
                )
                field = AllChem.UFFGetMoleculeForceField(mol_with_h, confId=conf_id)
        except Exception:
            return fail(TextKey.MU_UNAVAILABLE_OPTIMIZATION, len(conf_ids), conf_id=conf_id)
        if status != 0 or field is None:
            return fail(TextKey.MU_UNAVAILABLE_OPTIMIZATION, len(conf_ids), conf_id=conf_id)

        try:
            energy = float(field.CalcEnergy())
        except Exception:
            return fail(TextKey.MU_UNAVAILABLE_ENERGY, len(conf_ids), conf_id=conf_id)
        if not math.isfinite(energy):
            return fail(TextKey.MU_UNAVAILABLE_ENERGY, len(conf_ids), conf_id=conf_id)

        try:
            vector = _dipole_vector(mol_with_h.GetConformer(conf_id), charges)
        except Exception:
            return fail(TextKey.MU_UNAVAILABLE_COORDINATES, len(conf_ids), conf_id=conf_id)
        magnitude = DEBYE_FACTOR * math.sqrt(
            math.fsum(component * component for component in vector)
        )
        if not math.isfinite(magnitude) or magnitude < 0.0:
            return fail(TextKey.MU_UNAVAILABLE_RESULT, len(conf_ids), conf_id=conf_id)

        energies.append(energy)
        magnitudes.append(magnitude)

    # The comparison quantity |<mu>| needs one atom-mapped frame.  Align a copy
    # using atom indices; the reported RMS magnitude does not depend on it.
    aligned_mol = Chem.Mol(mol_with_h)
    aligned_modulus: Optional[float] = None
    alignment_note = "atom-index alignment to the first conformer; diagnostic only"
    try:
        if len(conf_ids) > 1:
            AllChem.AlignMolConformers(aligned_mol, confIds=conf_ids)
        aligned_vectors = [
            _dipole_vector(aligned_mol.GetConformer(conf_id), charges)
            for conf_id in conf_ids
        ]
        aligned_weights = _boltzmann_weights(energies)
        aligned_mean_vector = tuple(
            math.fsum(
                weight * vector[axis]
                for weight, vector in zip(aligned_weights, aligned_vectors)
            )
            for axis in range(3)
        )
        candidate = DEBYE_FACTOR * math.sqrt(
            math.fsum(component * component for component in aligned_mean_vector)
        )
        if math.isfinite(candidate):
            aligned_modulus = candidate
    except Exception:
        alignment_note = "alignment unavailable; comparison vector average omitted"

    try:
        weights = _boltzmann_weights(energies)
        initial_weights = _boltzmann_weights(energies[:MU_CONFORMERS])
    except ValueError:
        return fail(TextKey.MU_UNAVAILABLE_ENERGY, len(conf_ids))

    mean_modulus = math.fsum(
        weight * magnitude for weight, magnitude in zip(weights, magnitudes)
    )
    rms = math.sqrt(
        math.fsum(
            weight * magnitude * magnitude
            for weight, magnitude in zip(weights, magnitudes)
        )
    )
    initial_rms = math.sqrt(
        math.fsum(
            weight * magnitude * magnitude
            for weight, magnitude in zip(initial_weights, magnitudes[:MU_CONFORMERS])
        )
    )
    if not all(
        math.isfinite(value) for value in (mean_modulus, rms, initial_rms)
    ):
        return fail(TextKey.MU_UNAVAILABLE_RESULT, len(conf_ids))
    if aligned_modulus is not None and not math.isfinite(aligned_modulus):
        return fail(TextKey.MU_UNAVAILABLE_RESULT, len(conf_ids))

    delta = abs(rms - initial_rms)
    tolerance_d = max(
        MU_CONVERGENCE_TOL_D, MU_CONVERGENCE_REL_TOL * rms
    )
    convergence: Dict[str, Any] = {
        "from_conformers": MU_CONFORMERS,
        "to_conformers": len(conf_ids),
        "delta_D": round(delta, 4),
        "tolerance_D": round(tolerance_d, 4),
        "converged": delta <= tolerance_d,
    }
    if not convergence["converged"]:
        return fail(
            TextKey.MU_UNAVAILABLE_CONVERGENCE, len(conf_ids), **convergence
        )

    return round(rms, 2), {
        "applicable": True,
        "conformers": len(conf_ids),
        "optimized_conformers": len(conf_ids),
        "converged": True,
        "convergence": convergence,
        "charge_model": "Gasteiger",
        "charge_sum": round(charge_sum, 12),
        "formal_charge": net_formal_charge,
        "local_formal_charges": local_formal_charges,
        "force_field": force_field,
        "geometry": "ETKDGv3",
        "optimization": f"per-conformer {force_field}, maxIters={MU_MAX_ITERS}, status checked",
        "temperature_K": TEMPERATURE_K,
        "origin": "unweighted atom centroid; translation-invariant for neutral molecules",
        "alignment": alignment_note,
        "averaging": tx(lang, TextKey.MU_INFO_AVERAGING),
        "quantity": "Boltzmann RMS magnitude of conformer dipole magnitudes",
        "conformer_dipoles": {
            "mean_modulus_D": round(mean_modulus, 3),
            "modulus_of_mean_vector_D": (
                round(aligned_modulus, 3) if aligned_modulus is not None else None
            ),
            "rms_D": round(rms, 3),
        },
        "units": "D",
        "conversion": f"e·Å to D, factor {DEBYE_FACTOR:g}",
        "source": SRC_MODEL_DIPOLE,
        "limitation": tx(lang, TextKey.MU_INFO_LIMITATION),
        "zwitterion_note": (
            tx(lang, TextKey.MU_INFO_ZWITTERION) if local_formal_charges else None
        ),
    }


def solve_onsager(rhs: float, n2: float) -> float:
    """Quadratic Onsager solution; kept for reference, not used by the API.

    The required density/molar volume is not available from SMILES alone, so
    the API deliberately does not call this function.
    """
    a = 2.0
    b = -(n2 + rhs * (n2 + 2.0) ** 2)
    c = -n2 * n2
    disc = b * b - 4.0 * a * c
    if disc < 0:
        return n2
    root = (-b + math.sqrt(disc)) / (2.0 * a)
    return max(n2, min(100.0, root))


def normalise_p0(snyder_p: float, dt: float, eps: float, et30: float) -> float:
    """Eq. (11) normalisation from section 1.5.4, used for validation only."""
    normalised = (
        snyder_p / 10.2
        + max(0.0, (dt - 14.0) / 10.0)
        + max(0.0, (eps - 1.9) / 20.0)
        + max(0.0, (et30 - 31.0) / 32.0)
    )
    return max(0.0, min(1.0, normalised / 4.0))


def features(smiles: str, lang: str | Lang) -> Dict[str, Any]:
    """Compute every defensible descriptor needed for classification from SMILES."""
    mol = parse(smiles, lang)
    with_h = Chem.AddHs(mol)
    groups = groups_of(mol)
    hbd, hba = hbd_hba(with_h)
    mu, mu_info = dipole_debye(with_h, lang)
    mw = Descriptors.MolWt(mol)
    mr = max(0.5, Descriptors.MolMR(mol))
    tpsa = Descriptors.TPSA(mol)
    logp = Descriptors.MolLogP(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    arom = rdMolDescriptors.CalcNumAromaticRings(mol)
    radicals = Descriptors.NumRadicalElectrons(mol)
    charges = [atom.GetFormalCharge() for atom in mol.GetAtoms()]
    net_charge = Chem.GetFormalCharge(mol)
    ionic = net_charge != 0
    local_formal_charges = any(charge != 0 for charge in charges)
    protic = hbd > 0
    fragments = len(Chem.GetMolFrags(mol))
    elements = {atom.GetAtomicNum() for atom in mol.GetAtoms()}
    elements_ok = elements <= ESOL_ELEMENTS
    organic = 6 in elements
    lewis_donor_sites = len(mol.GetSubstructMatches(LEWIS_DONOR_SMARTS))
    lewis_acid_sites = len(mol.GetSubstructMatches(LEWIS_ACCEPTOR_SMARTS))

    # εr is deliberately disabled.  Onsager needs the liquid molar volume (or
    # density); MolMR is a refractivity/polarizability descriptor, not a volume.
    # Deriving Vm from a fixed coefficient would fabricate the main input.
    eps: Optional[float] = None

    # ET(30), Snyder P', AN/DN, Kamlet–Taft and δT have no reliable model from
    # SMILES alone in this tool.  They are returned as None, never fabricated.
    return {
        "smiles": Chem.MolToSmiles(mol),
        "groups": [group.value for group in groups],
        "mu": mu,
        "mu_info": mu_info,
        "eps": eps,
        "dt": None,
        "et30": None,
        "snyder_p": None,
        "an": None,
        "dn": None,
        "gutmann": None,
        "alpha": None,
        "beta": None,
        "pi_star": None,
        "p0": None,
        "pn": None,
        "hbd": hbd,
        "hba": hba,
        "tpsa": round(tpsa, 2),
        "logp": round(logp, 2),
        "mw": round(mw, 2),
        "mr": round(mr, 2),
        "rot": rot,
        "arom": arom,
        "radicals": radicals,
        "ionic": ionic,
        "net_formal_charge": net_charge,
        "local_formal_charges": local_formal_charges,
        "protic": protic,
        "fragments": fragments,
        "elements_ok": elements_ok,
        "organic": organic,
        "lewis_donor_sites": lewis_donor_sites,
        "lewis_acid_sites": lewis_acid_sites,
    }


# ---------------------------------------------------------------------------
# Flag-based rules: ``|`` combines, ``&`` decides, if/elif/else resolves
# ---------------------------------------------------------------------------

def feature_flags(f: Dict[str, Any]) -> FeatureFlag:
    if f["mu"] is None:
        # Unknown dipole is neither evidence for nor against a dipole.
        flags = FeatureFlag.NONE
    else:
        flags = FeatureFlag.DIPOLE if f["mu"] >= 0.3 else FeatureFlag.NO_DIPOLE
    flags |= FeatureFlag.IONIC if f["ionic"] else FeatureFlag.NEUTRAL
    flags |= FeatureFlag.PROTIC if f["protic"] else FeatureFlag.APROTIC
    if f["hbd"]:
        flags |= FeatureFlag.HBD
    if f["hba"]:
        flags |= FeatureFlag.HBA
    if f["lewis_donor_sites"]:
        flags |= FeatureFlag.LEWIS_DONOR
    if f["lewis_acid_sites"]:
        flags |= FeatureFlag.LEWIS_ACCEPTOR
    for group in f["groups"]:
        flags |= GROUP_FLAG.get(GroupKey(group), FeatureFlag.NONE)
    return flags


def classify(value: Optional[float], system: SystemKey) -> Optional[GradeKey]:
    if value is None:
        return None
    for upper, grade in zip(THRESHOLDS[system], GRADE_ORDER):
        if value <= upper:
            return grade
    return GradeKey.HIGHLY_POLAR


def system_value(f: Dict[str, Any], system: SystemKey) -> Optional[float]:
    return f[SYSTEM_VALUE_FIELD[system]]


def grade_votes(rows: List[Dict[str, Any]]) -> PolarityFlag:
    votes = PolarityFlag(0)
    for row in rows:
        grade = row["grade"]
        if grade is not None:
            votes |= GRADE_FLAG[grade]
    return votes


def consensus_grade(votes: PolarityFlag) -> GradeKey:
    """Consensus is the most polar grade actually supported by available data."""
    for grade in reversed(GRADE_ORDER):
        if votes & GRADE_FLAG[grade]:
            return grade
    return GradeKey.UNAVAILABLE


def resolve_verdict(
    selected: Optional[GradeKey],
    consensus: GradeKey,
    selected_available: bool = True,
) -> Tuple[GradeKey, List[TextKey]]:
    """Verdict follows the aggregation; an unavailable selection is explicit."""
    if consensus is GradeKey.UNAVAILABLE:
        return consensus, [TextKey.RULE_CONSENSUS]
    if not selected_available:
        return consensus, [TextKey.RULE_UNAVAILABLE_SELECTED]
    if selected == consensus:
        return consensus, [TextKey.RULE_SELECTED]
    return consensus, [TextKey.RULE_CONSENSUS]


def structural_class(f: Dict[str, Any]) -> StructuralClassKey:
    flags = feature_flags(f)
    if flags & FeatureFlag.PROTIC:
        return StructuralClassKey.PROTIC_POLAR
    if (flags & FeatureFlag.ETHER) and (flags & FeatureFlag.CARBONYL):
        return StructuralClassKey.APROTIC_LOW_POLAR
    if flags & FeatureFlag.ETHER:
        return StructuralClassKey.APROTIC_LOW_POLAR
    if flags & (
        FeatureFlag.CARBONYL
        | FeatureFlag.SULFOXIDE
        | FeatureFlag.SULFONYL
        | FeatureFlag.NITRO
        | FeatureFlag.NITRILE
    ):
        return StructuralClassKey.APROTIC_POLAR
    if flags & (FeatureFlag.HALOGEN | FeatureFlag.AROMATIC | FeatureFlag.ALKYL):
        return StructuralClassKey.APROTIC_NONPOLAR
    if f["tpsa"] >= 12:
        return StructuralClassKey.APROTIC_LOW_POLAR
    return StructuralClassKey.APROTIC_NONPOLAR


# ---------------------------------------------------------------------------
# Mechanisms as enum rules with explicit structural-heuristic scores
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class MechanismRule:
    key: MechanismKey
    require_solvent: FeatureFlag = FeatureFlag.NONE
    require_solute: FeatureFlag = FeatureFlag.NONE
    forbid_pair: FeatureFlag = FeatureFlag.NONE
    predicate: Optional[Callable[[FeatureFlag, FeatureFlag], bool]] = None
    score: Callable[[Dict[str, Any], Dict[str, Any]], float] = lambda s, l: 0.0
    evidence: Callable[[Dict[str, Any], Dict[str, Any]], Dict[str, Any]] = lambda s, l: {}


def norm(value: float, maximum: float) -> float:
    return max(0.0, min(1.0, value / maximum))


def polarity_index(f: Dict[str, Any]) -> Optional[float]:
    """Structural polarity index in [0, 1], computed only from SMILES descriptors.

    Weights are an explicitly documented heuristic, not source scale values and
    not an experimental measurement.  An unavailable μ means the molecular
    dipole is undefined (ion/mixture), so no number is fabricated.  A net-zero
    zwitterion is not "ionic" by formal charge and its μ comes from the same
    neutral-molecule model; this number is a structural hint only, not a
    measured property of a zwitterionic liquid.
    """
    if f["mu"] is None:
        return None
    groups = set(f["groups"])
    w = POLARITY_INDEX_WEIGHTS
    value = (
        w["mu"] * norm(f["mu"], 3.0)
        + w["tpsa"] * norm(f["tpsa"], 60.0)
        + w["hbd"] * (1.0 if f["hbd"] else 0.0)
        + w["hba"] * norm(min(f["hba"], 3), 3.0)
        + w["polar_group"] * (1.0 if groups & POLAR_GROUP_KEYS else 0.0)
        + w["aromatic_acceptor"]
        * (1.0 if "aromatic" in groups and f["hba"] > 0 else 0.0)
        + w["negative_logp"] * norm(max(0.0, -f["logp"]), 3.0)
    )
    return round(max(0.0, min(1.0, value)), 4)


def grade_from_index(index: Optional[float]) -> GradeKey:
    if index is None:
        return GradeKey.UNAVAILABLE
    for upper, grade in zip(POLARITY_INDEX_BANDS, GRADE_ORDER):
        if index <= upper:
            return grade
    return GradeKey.HIGHLY_POLAR


def class_floor(f: Dict[str, Any]) -> GradeKey:
    """Structural hint, not a physical law or a measured lower bound.

    analyse() uses it only when no liquid-phase scale is available; it must
    never silently override a grade produced by another system.
    """
    if f["mu"] is None:
        return GradeKey.UNAVAILABLE
    if f["protic"] and f["logp"] < -0.3:
        return GradeKey.POLAR
    if f["protic"]:
        return GradeKey.MODERATELY_POLAR
    if "aromatic" in set(f["groups"]) and f["hba"] > 0:
        # e.g. pyridine: aromatic N acceptor with εr ≈ 12, μ(exp) ≈ 2.2 D.
        return GradeKey.LOW_POLAR
    return GradeKey.UNAVAILABLE


def strongest_grade(*grades: GradeKey) -> GradeKey:
    candidates = [g for g in grades if g is not GradeKey.UNAVAILABLE]
    if not candidates:
        return GradeKey.UNAVAILABLE
    return max(candidates, key=lambda g: GRADE_ORDER.index(g))


def _mu(f: Dict[str, Any]) -> float:
    return f["mu"] or 0.0


def _hbond_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    return bool(
        ((solvent & FeatureFlag.HBD) and (solute & FeatureFlag.HBA))
        or ((solvent & FeatureFlag.HBA) and (solute & FeatureFlag.HBD))
    )


def _ion_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    """At least one real ion is required; a neutral pair never qualifies."""
    return bool((solvent | solute) & FeatureFlag.IONIC)


def _ion_dipole_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    """Ion–dipole needs an ion on one side and a dipolar partner on the other."""
    if (solvent & FeatureFlag.IONIC) and (solute & FeatureFlag.IONIC):
        return False
    return bool(
        ((solvent & FeatureFlag.IONIC) and (solute & POLAR_SOLVENT_FEATURES))
        or ((solute & FeatureFlag.IONIC) and (solvent & POLAR_SOLVENT_FEATURES))
    )


def _ion_induced_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    """Ion-induced dipole needs an ion and a distinct neutral polarizable partner."""
    return bool(_ion_pair(solvent, solute)) and not bool(
        (solvent & FeatureFlag.IONIC) and (solute & FeatureFlag.IONIC)
    )


def _polar_partner(
    solvent: Dict[str, Any], solute: Dict[str, Any]
) -> Dict[str, Any]:
    """Return the non-ionic side of an ion/neutral interaction."""
    return solute if solvent["ionic"] else solvent


def _pi_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    """π–π needs two π systems; ion–π needs one π system and one ion."""
    aromatic_pair = bool((solvent & FeatureFlag.AROMATIC) and (solute & FeatureFlag.AROMATIC))
    ion_pi = bool(
        ((solvent & FeatureFlag.AROMATIC) and (solute & FeatureFlag.IONIC))
        or ((solute & FeatureFlag.AROMATIC) and (solvent & FeatureFlag.IONIC))
    )
    return aromatic_pair or ion_pi


def _lewis_pair(solvent: FeatureFlag, solute: FeatureFlag) -> bool:
    """Complementary Lewis acid/base pair, not two generic lone-pair donors."""
    return bool(
        ((solvent & FeatureFlag.LEWIS_DONOR) and (solute & FeatureFlag.LEWIS_ACCEPTOR))
        or ((solvent & FeatureFlag.LEWIS_ACCEPTOR) and (solute & FeatureFlag.LEWIS_DONOR))
    )


MECHANISM_RULES: Tuple[MechanismRule, ...] = (
    MechanismRule(
        MechanismKey.DISPERSION,
        score=lambda s, l: min(
            0.75,
            0.12 + 0.25 * norm(l["mr"], 100) + 0.2 * norm(l["mw"], 300)
            + 0.13 * norm(l["arom"], 2),
        ),
        evidence=lambda s, l: {
            "mw": l["mw"], "mr": l["mr"], "arom": l["arom"],
        },
    ),
    MechanismRule(
        MechanismKey.DIPOLE_DIPOLE,
        require_solvent=FeatureFlag.DIPOLE,
        require_solute=FeatureFlag.DIPOLE,
        forbid_pair=FeatureFlag.IONIC,
        score=lambda s, l: min(
            0.85, 0.12 + 0.36 * norm(_mu(s), 4.0) + 0.36 * norm(_mu(l), 4.0)
        ),
        evidence=lambda s, l: {
            "mu_solvent": _mu(s), "mu_solute": _mu(l),
        },
    ),
    MechanismRule(
        MechanismKey.HBOND,
        forbid_pair=FeatureFlag.IONIC,
        predicate=_hbond_pair,
        score=lambda s, l: min(
            0.85,
            0.10 + 0.20 * min(1.0, s["hbd"] / 2) + 0.20 * min(1.0, s["hba"] / 2)
            + 0.20 * min(1.0, l["hbd"] / 2) + 0.20 * min(1.0, l["hba"] / 2),
        ),
        evidence=lambda s, l: {
            "hbd_solvent": s["hbd"], "hba_solvent": s["hba"],
            "hbd_solute": l["hbd"], "hba_solute": l["hba"],
        },
    ),
    MechanismRule(
        MechanismKey.ION_DIPOLE,
        predicate=_ion_dipole_pair,
        score=lambda s, l: min(
            0.75,
            0.15 + 0.30 * norm(_mu(_polar_partner(s, l)), 4.0)
            + 0.20 * norm(len(_polar_partner(s, l)["groups"]), 5)
            + 0.10 * norm(_polar_partner(s, l)["mr"], 100),
        ),
        evidence=lambda s, l: {
            "charge_solvent": int(s["ionic"]),
            "charge_solute": int(l["ionic"]),
            "mu_partner": _mu(_polar_partner(s, l)),
        },
    ),
    MechanismRule(
        MechanismKey.ION_INDUCED,
        predicate=_ion_induced_pair,
        score=lambda s, l: min(
            0.55,
            0.10 + 0.30 * norm(_polar_partner(s, l)["mr"], 100)
            + 0.15 * norm(_polar_partner(s, l)["arom"], 2),
        ),
        evidence=lambda s, l: {
            "charge_solvent": int(s["ionic"]),
            "charge_solute": int(l["ionic"]),
            "mr_partner": _polar_partner(s, l)["mr"],
            "arom_partner": _polar_partner(s, l)["arom"],
        },
    ),
    MechanismRule(
        MechanismKey.PI,
        predicate=_pi_pair,
        score=lambda s, l: min(
            0.55, 0.10 + 0.25 * norm(l["arom"], 2) + 0.20 * norm(s["arom"], 2)
        ),
        evidence=lambda s, l: {
            "arom_solvent": s["arom"], "arom_solute": l["arom"],
            "ion_pair": int(
                (s["ionic"] and l["arom"] > 0) or (l["ionic"] and s["arom"] > 0)
            ),
        },
    ),
    MechanismRule(
        MechanismKey.LEWIS,
        predicate=_lewis_pair,
        score=lambda s, l: min(
            0.75,
            0.10 + 0.25 * min(1.0, s["lewis_donor_sites"] / 2)
            + 0.25 * min(1.0, l["lewis_acid_sites"] / 2)
            + 0.15 * min(1.0, l["lewis_donor_sites"] / 2)
            + 0.15 * min(1.0, s["lewis_acid_sites"] / 2),
        ),
        evidence=lambda s, l: {
            "donor_solvent": s["lewis_donor_sites"],
            "acceptor_solvent": s["lewis_acid_sites"],
            "donor_solute": l["lewis_donor_sites"],
            "acceptor_solute": l["lewis_acid_sites"],
        },
    ),
)


def strength_key(score: float) -> StrengthKey:
    if score < 0.33:
        return StrengthKey.WEAK
    if score < 0.66:
        return StrengthKey.MODERATE
    return StrengthKey.STRONG


def mechanisms(
    solvent: Dict[str, Any], solute: Dict[str, Any], lang: str | Lang
) -> Dict[str, List[Dict[str, Any]]]:
    solvent_flags = feature_flags(solvent)
    solute_flags = feature_flags(solute)
    pair_flags = solvent_flags | solute_flags

    applied: List[Dict[str, Any]] = []
    excluded: List[Dict[str, Any]] = []
    for rule in MECHANISM_RULES:
        matches = (
            (solvent_flags & rule.require_solvent) == rule.require_solvent
            and (solute_flags & rule.require_solute) == rule.require_solute
            and not (pair_flags & rule.forbid_pair)
            and (rule.predicate is None or rule.predicate(solvent_flags, solute_flags))
        )
        if matches:
            score = min(0.9, max(0.0, rule.score(solvent, solute)))
            evidence = {
                key: round(value, 2) if isinstance(value, float) else value
                for key, value in rule.evidence(solvent, solute).items()
            }
            applied.append({
                "key": rule.key.value,
                "name": tx(lang, MECH_TEXT[rule.key]),
                "score": round(score, 2),
                "score_type": ScoreTypeKey.STRUCTURAL_HEURISTIC.value,
                "score_type_label": tx(lang, TextKey.SCORE_TYPE_STRUCTURAL),
                "strength": tx(lang, STRENGTH_TEXT[strength_key(score)]),
                "evidence": evidence,
                "evidence_text": tx(lang, MECH_EVIDENCE_TEXT[rule.key], **evidence),
            })
        else:
            exclusion = MECH_EXCLUSION[rule.key]
            excluded.append({
                "key": rule.key.value,
                "name": tx(lang, MECH_TEXT[rule.key]),
                "reason": tx(lang, EXCLUSION_TEXT[exclusion]),
            })
    applied.sort(key=lambda row: row["score"], reverse=True)
    return {"applied": applied, "excluded": excluded}


def solubility(f: Dict[str, Any], lang: str | Lang) -> Dict[str, Any]:
    """Delaney ESOL: aqueous solubility QSPR, not compatibility with any solvent."""
    base = {
        "source": SRC_ESOL,
        "medium_key": "water",
        "medium": tx(lang, TextKey.SOLUBILITY_MEDIUM_WATER),
        "note": tx(lang, TextKey.SOLUBILITY_WATER_NOTE),
        "level_basis": tx(lang, TextKey.SOLUBILITY_LEVEL_NOTE),
        "method": tx(lang, TextKey.METHOD_ESOL),
        "evidence": EvidenceKey.MODEL_PREDICTION.value,
        "evidence_label": tx(lang, EVIDENCE_TEXT[EvidenceKey.MODEL_PREDICTION]),
        "uncertainty": tx(lang, TextKey.UNCERTAINTY_MODEL),
        "applicability": tx(lang, TextKey.APPLICABILITY_ORGANIC),
    }

    # Delaney's model was fitted to neutral, single-component organic solutes.
    # Salts, mixtures, radicals, unusual elements and very large molecules are
    # outside that domain and must not receive a numerical prediction.
    applicable = (
        not f["ionic"]
        and f["fragments"] == 1
        and f["radicals"] == 0
        and f["elements_ok"]
        and f["organic"]
        and f["mw"] <= 1000
    )
    if not applicable:
        return {
            **base,
            "available": False,
            "level": None,
            "label": tx(lang, TextKey.GRADE_UNAVAILABLE),
            "logS_mol_L": None,
            "mg_per_mL": None,
            "reason": tx(lang, TextKey.UNKNOWN_ESOL_APPLICABILITY),
            "factors": [],
            "evidence": EvidenceKey.UNKNOWN.value,
            "evidence_label": tx(lang, EVIDENCE_TEXT[EvidenceKey.UNKNOWN]),
        }

    log_s = 0.16 - 0.63 * f["logp"] - 0.0062 * f["mw"] \
        + 0.066 * f["rot"] - 0.74 * f["arom"]
    log_s = max(-8.0, min(2.0, log_s))
    mg_ml = (10 ** log_s) * f["mw"]
    if log_s >= -1:
        level = SolubilityLevel.EXCELLENT
    elif log_s >= -2:
        level = SolubilityLevel.GOOD
    elif log_s >= -3:
        level = SolubilityLevel.MODERATE
    elif log_s >= -4:
        level = SolubilityLevel.LIMITED
    else:
        level = SolubilityLevel.POOR
    flags = feature_flags(f)
    factors = [
        {"label": tx(lang, FACTOR_TEXT["logp"]), "value": f["logp"]},
        {"label": tx(lang, FACTOR_TEXT["mw"]), "value": f["mw"]},
        {"label": tx(lang, FACTOR_TEXT["tpsa"]), "value": f["tpsa"]},
        {"label": tx(lang, FACTOR_TEXT["hbdhba"]),
         "value": f"{f['hbd']}/{f['hba']}"},
        {"label": tx(lang, FACTOR_TEXT["aromatic"]), "value": f["arom"]},
        {"label": tx(lang, FACTOR_TEXT["charge"]),
         "value": tx(lang, TextKey.FACTOR_ION_VALUE) if flags & FeatureFlag.IONIC else 0},
        {"label": tx(lang, FACTOR_TEXT["rot"]), "value": f["rot"]},
    ]
    return {
        **base,
        "available": True,
        "level": level.value,
        "label": tx(lang, LEVEL_TEXT[level]),
        "logS_mol_L": round(log_s, 2),
        "mg_per_mL": round(mg_ml, 3),
        "factors": factors,
        "reason": None,
    }


def confidence(
    f: Dict[str, Any],
    systems: List[Dict[str, Any]],
    parameters: List[Dict[str, Any]],
    lang: str | Lang,
    selected_available: bool = True,
) -> Dict[str, Any]:
    """Confidence follows data provenance, not successful SMILES parsing."""
    known = sum(row["value"] is not None for row in parameters)
    total = len(parameters)
    unknown = total - known
    available_systems = sum(row["available"] for row in systems)
    experimental = sum(
        row["evidence"] == "experimental" for row in parameters
    )
    applicability_ok = (
        f["fragments"] == 1
        and f["elements_ok"]
        and f["radicals"] == 0
        and f["mw"] <= 1000
        and f["mu_info"]["applicable"]
    )

    if unknown == 0 and experimental > 0 and available_systems >= 6 and applicability_ok:
        level = ConfidenceKey.HIGH
    elif unknown <= 2 and f["mu"] is not None and available_systems >= 3 and applicability_ok:
        level = ConfidenceKey.MEDIUM
    else:
        level = ConfidenceKey.LOW

    return {
        "level": level.value,
        "label": tx(lang, CONFIDENCE_TEXT[level]),
        "factors": [
            tx(lang, TextKey.CONFIDENCE_FACTOR_DATA,
               known=known, total=total, unknown=unknown),
            tx(lang, TextKey.CONFIDENCE_FACTOR_SYSTEMS,
               available=available_systems, total=len(systems)),
            tx(lang, TextKey.CONFIDENCE_FACTOR_EXPERIMENTAL, count=experimental),
            tx(lang, TextKey.CONFIDENCE_FACTOR_APPLICABILITY,
               status="ok" if applicability_ok else "limited"),
            tx(lang, TextKey.CONFIDENCE_FACTOR_SELECTED,
               status=tx(
                   lang,
                   TextKey.SELECTED_AVAILABLE if selected_available
                   else TextKey.SYSTEM_UNAVAILABLE,
               )),
            tx(lang, TextKey.NOTE_ESTIMATES),
            tx(lang, TextKey.NOTE_TEMPERATURE),
        ],
    }


# ---------------------------------------------------------------------------
# API
# ---------------------------------------------------------------------------

def parameter_row(
    lang: str | Lang,
    key: str,
    value: Any,
    units: str,
    method: TextKey,
    evidence: EvidenceKey,
    uncertainty: TextKey,
    applicability: TextKey,
    reason: Optional[TextKey] = None,
    source: str = SRC_NONE,
) -> Dict[str, Any]:
    return {
        "key": key,
        "label": tx(lang, PARAM_TEXT[key]),
        "value": value,
        "units": units,
        "source": source,
        "method": tx(lang, method),
        "evidence": evidence.value,
        "evidence_label": tx(lang, EVIDENCE_TEXT[evidence]),
        "uncertainty": tx(lang, uncertainty),
        "applicability": tx(lang, applicability),
        "reason": tx(lang, reason) if reason is not None else None,
    }


def analyse(
    smiles: str,
    system: str | SystemKey,
    solvent_smiles: str,
    lang: str | Lang,
) -> Dict[str, Any]:
    lang = as_lang(lang)
    try:
        system_key = SystemKey(system)
    except ValueError:
        raise HTTPException(
            status_code=400, detail=tx(lang, TextKey.UNKNOWN_SYSTEM)
        ) from None

    solute = features(smiles, lang)
    solvent = features(solvent_smiles or "O", lang)
    solute_flags = feature_flags(solute)
    unavailable_reason = tx(lang, TextKey.UNKNOWN_NO_MODEL)
    mu_reason_key = MU_REASON_TEXT.get(
        solute["mu_info"].get("reason_key", ""), TextKey.UNKNOWN_NO_MODEL
    )
    mu_reason = tx(lang, mu_reason_key)

    grade_rows: List[Dict[str, Any]] = []
    for key in SystemKey:
        value = system_value(solute, key)
        grade_rows.append({
            "key": key,
            "value": value,
            "grade": classify(value, key),
        })

    votes = grade_votes(grade_rows)
    consensus = consensus_grade(votes)
    selected_row = next(row for row in grade_rows if row["key"] is system_key)
    selected_available = selected_row["grade"] is not None
    verdict_grade, rules = resolve_verdict(
        selected_row["grade"], consensus, selected_available
    )
    index = polarity_index(solute)
    index_grade = grade_from_index(index)
    floor = class_floor(solute)
    # The raw μ bands are a poor solvent-polarity scale and are replaced by the
    # calibrated index when no physical liquid-phase scale is available.  The
    # index and the structural floor are heuristics: if a real scale (P°, εr, …)
    # is available it decides alone and cannot be raised by a hint.
    physical_available = any(
        row["grade"] is not None and row["key"] is not SystemKey.DIPOLE
        for row in grade_rows
    )
    if not physical_available:
        raised = strongest_grade(index_grade, floor)
        if raised is not verdict_grade:
            rules.append(TextKey.RULE_INDEX_FLOOR)
        verdict_grade = raised

    systems = []
    for row in grade_rows:
        grade = row["grade"]
        systems.append({
            "key": row["key"].value,
            "name": tx(lang, SYSTEM_TEXT[row["key"]]),
            "basis": tx(lang, SYSTEM_BASIS[row["key"]]),
            "value": row["value"],
            "available": grade is not None,
            "grade_key": grade.value if grade else None,
            "grade": tx(lang, GRADE_TEXT[grade]) if grade else tx(
                lang, GRADE_TEXT[GradeKey.UNAVAILABLE]
            ),
            "reason": None if grade is not None else unavailable_reason,
        })

    contradictions = []
    for left, right in (
        (SystemKey.RATIONAL, SystemKey.DIPOLE),
        (SystemKey.HANSEN, SystemKey.DIPOLE),
        (SystemKey.REICHARDT, SystemKey.DIPOLE),
    ):
        left_grade = next(row["grade"] for row in grade_rows if row["key"] is left)
        right_grade = next(row["grade"] for row in grade_rows if row["key"] is right)
        if left_grade is not None and right_grade is not None and left_grade != right_grade:
            contradictions.append({
                "systems": f"{left.value} vs {right.value}",
                "text": tx(
                    lang,
                    TextKey.CONTRADICTION,
                    left=tx(lang, SYSTEM_TEXT[left]),
                    left_grade=tx(lang, GRADE_TEXT[left_grade]),
                    right=tx(lang, SYSTEM_TEXT[right]),
                    right_grade=tx(lang, GRADE_TEXT[right_grade]),
                ),
            })

    struct = structural_class(solute)
    protic_key = TextKey.PROTIC if solute_flags & FeatureFlag.PROTIC else TextKey.APROTIC

    parameters = [
        parameter_row(
            lang, "mu", solute["mu"], "D", TextKey.METHOD_DIPOLE,
            EvidenceKey.MODEL_PREDICTION if solute["mu"] is not None
            else EvidenceKey.UNKNOWN,
            TextKey.UNCERTAINTY_MODEL if solute["mu"] is not None
            else TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL,
            None if solute["mu"] is not None else mu_reason_key,
            source=SRC_MODEL_DIPOLE if solute["mu"] is not None else SRC_NONE,
        ),
        parameter_row(
            lang, "eps", None, "-", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_DENSITY,
            source=SRC_NONE,
        ),
        parameter_row(
            lang, "dt", None, "MPa^0.5", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "et30", None, "kcal/mol", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "snyder_p", None, "-", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "an_dn", None, "-", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "kt", None, "-", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "p0", None, "-", TextKey.METHOD_NONE,
            EvidenceKey.UNKNOWN, TextKey.UNKNOWN_NO_MODEL,
            TextKey.APPLICABILITY_STRUCTURAL, TextKey.UNKNOWN_NO_MODEL,
        ),
        parameter_row(
            lang, "hbd_hba", f"{solute['hbd']}/{solute['hba']}", "-",
            TextKey.METHOD_RDKIT, EvidenceKey.COMPUTED_DESCRIPTOR,
            TextKey.UNCERTAINTY_DESCRIPTOR, TextKey.APPLICABILITY_STRUCTURAL,
            source=SRC_RDKIT,
        ),
    ]

    return {
        "smiles": solute["smiles"],
        "input_smiles": smiles.strip(),
        "computed_from_smiles": True,
        "verdict": {
            "grade_key": verdict_grade.value,
            "grade": tx(lang, GRADE_TEXT[verdict_grade]),
            "selected_system": tx(lang, SYSTEM_TEXT[system_key]),
            "selected_grade_key": selected_row["grade"].value if selected_row["grade"] else None,
            "selected_grade": tx(
                lang, GRADE_TEXT[selected_row["grade"]]
            ) if selected_row["grade"] else tx(
                lang, GRADE_TEXT[GradeKey.UNAVAILABLE]
            ),
            "selected_available": selected_available,
            "selected_reason": (
                None if selected_available else tx(lang, TextKey.SYSTEM_UNAVAILABLE)
            ),
            "consensus_grade_key": consensus.value,
            "consensus_grade": tx(lang, GRADE_TEXT[consensus]),
            "basis": tx(lang, TextKey.VERDICT_BASIS_CONSENSUS),
            "value": selected_row["value"],
            "index": index,
            "index_grade_key": index_grade.value,
            "index_grade": tx(lang, GRADE_TEXT[index_grade]),
            "class_floor_key": (
                floor.value if floor is not GradeKey.UNAVAILABLE else None
            ),
            "class_floor": tx(lang, GRADE_TEXT[floor]),
        },
        "dipole": {
            "value": solute["mu"],
            "units": "D",
            "text": mu_reason if solute["mu"] is None else tx(
                lang,
                TextKey.DIPOLE_YES if solute_flags & FeatureFlag.DIPOLE
                else TextKey.DIPOLE_NO,
                v=solute["mu"],
            ),
            "method": tx(lang, TextKey.METHOD_DIPOLE),
            "evidence": (
                EvidenceKey.MODEL_PREDICTION.value if solute["mu"] is not None
                else EvidenceKey.UNKNOWN.value
            ),
            "conformers": solute["mu_info"]["conformers"],
            "info": solute["mu_info"],
        },
        "studfile": {
            "class_key": struct.value,
            "class": tx(lang, STRUCT_TEXT[struct]),
            "protic": tx(lang, protic_key),
            "p0": None,
            "pn": None,
            "source": SRC_STUDFILE,
            "reason": unavailable_reason,
        },
        "systems": systems,
        "flags": {
            "features": flag_names(solute_flags),
            "polarity_votes": flag_names(votes),
            "rule_keys": [rule.value for rule in rules],
            "rules": [tx(lang, rule) for rule in rules],
        },
        "parameters": parameters,
        "mechanisms": mechanisms(solvent, solute, lang),
        "solubility": solubility(solute, lang),
        "solvent_smiles": solvent["smiles"],
        "contradictions": contradictions,
        "confidence": confidence(solute, systems, parameters, lang, selected_available),
        "notes": [
            tx(lang, TextKey.NOTE_CLASS),
            tx(lang, TextKey.NOTE_ESTIMATES),
            tx(lang, TextKey.NOTE_TEMPERATURE),
            unavailable_reason,
        ],
    }


@router.get("/api/analyze")
def api_analyze(
    smiles: str = Query(..., description="SMILES of the molecule to analyse"),
    system: SystemKey = Query(SystemKey.RATIONAL),
    solvent_smiles: str = Query("O", description="SMILES of the solvent"),
    lang: Lang = Query(Lang.RU),
) -> Dict[str, Any]:
    return analyse(smiles, system, solvent_smiles, lang)


@router.get("/api/systems")
def api_systems(lang: Lang = Query(Lang.RU)) -> Dict[str, Any]:
    return {
        "systems": [
            {
                "key": key.value,
                "name": tx(lang, SYSTEM_TEXT[key]),
                "basis": tx(lang, SYSTEM_BASIS[key]),
            }
            for key in SystemKey
        ],
        "grades": [
            {"key": grade.value, "label": tx(lang, GRADE_TEXT[grade])}
            for grade in (*GRADE_ORDER, GradeKey.UNAVAILABLE)
        ],
    }
