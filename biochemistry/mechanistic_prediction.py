"""
Mechanistic / AOP prediction (prototype).

Rule-based structural-alert pipeline:
  structural alert -> Molecular Initiating Event (MIE) -> Key Event (KE) -> Adverse Outcome (AO)

This is a screening/prioritization heuristic with explicit provenance/limitations.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .models import Provenance, SourceName

logger = logging.getLogger(__name__)


@dataclass
class StructuralAlert:
    alert_id: str
    name: str
    smarts: str
    description: str
    severity: str  # low/medium/high
    matched_atoms: List[int] = field(default_factory=list)


@dataclass
class AOPLink:
    aop_id: str
    alert_id: str
    alert_name: str
    mie: str
    key_events: List[str]
    adverse_outcome: str
    ao_category: str
    confidence: str
    evidence_basis: str


@dataclass
class MechanisticResult:
    query_smiles: str
    alerts: List[StructuralAlert]
    aop_links: List[AOPLink]
    overall_mechanistic_score: float
    risk_category: str
    limitations: List[str]
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    processing_time: float = 0.0

    @property
    def summary(self) -> Dict[str, Any]:
        return {
            "n_alerts": len(self.alerts),
            "n_aop_links": len(self.aop_links),
            "overall_mechanistic_score": self.overall_mechanistic_score,
            "risk_category": self.risk_category,
            "ao_categories": sorted({a.ao_category for a in self.aop_links}),
            "processing_time": self.processing_time,
        }


# Alert catalog with AOP-style mapping (screening-level).
ALERT_CATALOG: List[Dict[str, Any]] = [
    {
        "alert_id": "A001",
        "name": "epoxide",
        "smarts": "C1OC1",
        "description": "Epoxide ring (strained electrophile).",
        "severity": "high",
        "mie": "Covalent binding to proteins/DNA (electrophilic alkylation)",
        "key_events": ["Cellular macromolecule adduct formation", "DNA/protein damage response", "Mutagenesis or cytotoxicity"],
        "adverse_outcome": "Mutagenicity / carcinogenicity or tissue cytotoxicity",
        "ao_category": "genotoxicity",
        "confidence": "medium",
        "evidence_basis": "Common structural alert; mechanism depends on context and metabolism.",
    },
    {
        "alert_id": "A002",
        "name": "aromatic_nitro",
        "smarts": "[$(c[N+](=O)[O-]),$([N+](=O)[O-]c)]",
        "description": "Aromatic nitro group (reducible to reactive intermediates).",
        "severity": "high",
        "mie": "Nitroreduction to nitroso/hydroxylamine reactive metabolites",
        "key_events": ["Reactive metabolite formation", "DNA adducts / oxidative stress", "Genomic instability"],
        "adverse_outcome": "Mutagenicity / carcinogenicity",
        "ao_category": "genotoxicity",
        "confidence": "medium",
        "evidence_basis": "Well-known alert class; potency highly structure-dependent.",
    },
    {
        "alert_id": "A003",
        "name": "aromatic_primary_amine",
        "smarts": "[c][NX3;H2]",
        "description": "Aromatic primary amine (can undergo metabolic activation).",
        "severity": "medium",
        "mie": "N-oxidation/N-acetylation leading to reactive nitrenium intermediates",
        "key_events": ["Metabolic activation", "DNA adduct formation", "Mutation fixation"],
        "adverse_outcome": "Mutagenicity / carcinogenicity",
        "ao_category": "genotoxicity",
        "confidence": "medium",
        "evidence_basis": "Classic aromatic amine alert; requires metabolic context.",
    },
    {
        "alert_id": "A004",
        "name": "michael_acceptor",
        "smarts": "[CH2]=[CH]-C(=O)-[#6,#7,#8]",
        "description": "Alpha,beta-unsaturated carbonyl (Michael acceptor).",
        "severity": "medium",
        "mie": "Covalent Michael addition to nucleophilic biomolecules (e.g., GSH, protein thiols)",
        "key_events": ["Protein thiol depletion/adducts", "Oxidative stress / NRF2 activation", "Cell injury or sensitization"],
        "adverse_outcome": "Cytotoxicity / skin sensitization / organ toxicity",
        "ao_category": "reactivity",
        "confidence": "medium",
        "evidence_basis": "Electrophilicity alert; actual potency varies with reactivity and exposure.",
    },
    {
        "alert_id": "A005",
        "name": "acyl_halide",
        "smarts": "[CX3](=[OX1])[F,Cl,Br,I]",
        "description": "Acyl halide (highly reactive acylating agent).",
        "severity": "high",
        "mie": "Rapid acylation of proteins/nucleophiles",
        "key_events": ["Protein modification", "Local tissue damage / irritation", "Inflammatory response"],
        "adverse_outcome": "Acute cytotoxicity / corrosivity / irritation",
        "ao_category": "acute_toxicity",
        "confidence": "medium",
        "evidence_basis": "Reactive chemistry alert; hydrolysis may reduce systemic exposure.",
    },
    {
        "alert_id": "A006",
        "name": "aldehyde",
        "smarts": "[CX3H1](=O)[#6]",
        "description": "Aldehyde group (electrophilic carbonyl).",
        "severity": "medium",
        "mie": "Schiff base/adduct formation with proteins and DNA",
        "key_events": ["Protein/DNA adducts", "Cellular stress", "Tissue irritation or cytotoxicity"],
        "adverse_outcome": "Irritation / cytotoxicity (context-dependent genotoxicity)",
        "ao_category": "reactivity",
        "confidence": "low",
        "evidence_basis": "Aldehyde reactivity varies widely; metabolic detoxification common.",
    },
    {
        "alert_id": "A007",
        "name": "organophosphate_ester",
        "smarts": "P(=O)(O)(O)O",
        "description": "Phosphate/phosphoester-like motif (class-level alert).",
        "severity": "medium",
        "mie": "Interaction with serine hydrolases (class-level; structure-specific)",
        "key_events": ["Enzyme inhibition (potential cholinesterase interaction)", "Neurotransmitter accumulation", "Neurotoxicity signs"],
        "adverse_outcome": "Neurotoxicity (organophosphate-like; structure-dependent)",
        "ao_category": "neurotoxicity",
        "confidence": "low",
        "evidence_basis": "Coarse class alert; many phosphates are benign (e.g., endogenous).",
    },
    {
        "alert_id": "A008",
        "name": "nitrogen_mustard_like",
        "smarts": "N(CCCl)CCCl",
        "description": "Bis(2-chloroethyl)amine motif (alkylating agent).",
        "severity": "high",
        "mie": "DNA/protein alkylation via aziridinium intermediate",
        "key_events": ["DNA crosslinks/adducts", "Replication stress", "Cell death or mutation"],
        "adverse_outcome": "Severe cytotoxicity / mutagenicity / carcinogenicity",
        "ao_category": "genotoxicity",
        "confidence": "high",
        "evidence_basis": "Well-established alkylating toxicophore.",
    },
    {
        "alert_id": "A009",
        "name": "phenol",
        "smarts": "[c][OH]",
        "description": "Phenolic OH (can be bioactivated to quinone species in some contexts).",
        "severity": "low",
        "mie": "Oxidation to quinone/semiquinone metabolites (context-dependent)",
        "key_events": ["Redox cycling / reactive metabolite formation", "Oxidative stress", "Cellular injury"],
        "adverse_outcome": "Hepatotoxicity / skin irritation (context-dependent)",
        "ao_category": "oxidative_stress",
        "confidence": "low",
        "evidence_basis": "Common motif; hazard depends on substitution and metabolism.",
    },
    {
        "alert_id": "A010",
        "name": "halogenated_aromatic",
        "smarts": "c[F,Cl,Br,I]",
        "description": "Halogenated aromatic carbon (persistence/bioactivation potential).",
        "severity": "low",
        "mie": "Metabolic activation or receptor-mediated signaling (structure-dependent)",
        "key_events": ["Bioaccumulation / receptor interaction", "Altered gene expression", "Chronic toxicity"],
        "adverse_outcome": "Chronic toxicity / endocrine or hepatic effects (class-level)",
        "ao_category": "chronic_toxicity",
        "confidence": "low",
        "evidence_basis": "Class-level persistence/ADME alert; not a direct toxicity mechanism.",
    },
]


class MechanisticPredictionEngine:
    """Rule-based structural alert -> MIE -> KE -> AO predictor."""

    def __init__(self) -> None:
        self.catalog = ALERT_CATALOG
        self._patterns: List[Dict[str, Any]] = []
        for entry in self.catalog:
            patt = Chem.MolFromSmarts(entry["smarts"])
            if patt is None:
                logger.warning("Invalid SMARTS for alert %s: %s", entry["alert_id"], entry["smarts"])
                continue
            item = dict(entry)
            item["_mol"] = patt
            self._patterns.append(item)

    def list_alerts(self) -> List[Dict[str, Any]]:
        return [
            {k: v for k, v in e.items() if k != "_mol"}
            for e in self._patterns
        ]

    def _score(self, alerts: List[StructuralAlert], mol: Chem.Mol) -> float:
        sev_weight = {"low": 0.15, "medium": 0.35, "high": 0.6}
        score = 0.0
        for a in alerts:
            score += sev_weight.get(a.severity, 0.2)
        # mild modifier: high lipophilicity can increase concern
        try:
            logp = float(Descriptors.MolLogP(mol))
            if logp > 3:
                score += 0.05
        except Exception:
            pass
        return float(max(0.0, min(1.0, score)))

    def predict(self, smiles: str) -> MechanisticResult:
        start = time.perf_counter()
        if smiles is None or not str(smiles).strip():
            raise ValueError("SMILES string is required")
        smiles = str(smiles).strip()
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles}")

        alerts: List[StructuralAlert] = []
        links: List[AOPLink] = []

        for entry in self._patterns:
            patt = entry["_mol"]
            matches = mol.GetSubstructMatches(patt)
            if not matches:
                continue
            atom_indices = sorted({idx for match in matches for idx in match})
            alerts.append(
                StructuralAlert(
                    alert_id=entry["alert_id"],
                    name=entry["name"],
                    smarts=entry["smarts"],
                    description=entry["description"],
                    severity=entry["severity"],
                    matched_atoms=atom_indices,
                )
            )
            links.append(
                AOPLink(
                    aop_id=f"AOP-{entry['alert_id']}",
                    alert_id=entry["alert_id"],
                    alert_name=entry["name"],
                    mie=entry["mie"],
                    key_events=list(entry["key_events"]),
                    adverse_outcome=entry["adverse_outcome"],
                    ao_category=entry["ao_category"],
                    confidence=entry["confidence"],
                    evidence_basis=entry["evidence_basis"],
                )
            )

        score = self._score(alerts, mol)
        if score >= 0.75:
            risk = "high"
        elif score >= 0.45:
            risk = "moderate"
        elif score >= 0.15:
            risk = "low"
        else:
            risk = "very_low"

        evidence = [
            Provenance(
                source=SourceName.PREDICTION,
                record_id="mechanistic_aop_rules_v1",
                url="",
                field="mechanistic_aop_prediction",
                claim="Predicted mechanistic AOP links from structural alerts",
                method="structural_alert_to_aop_mapping",
                retrieved_at=datetime.now(timezone.utc),
                limitations=[
                    "Rule-based screening only; alerts are not proof of toxicity.",
                    "AOP links are generic templates and may not apply to all analogs.",
                    "Metabolism, exposure, and dose are not modeled.",
                ],
            )
        ]

        limitations = [
            "Screening/prototype only; not a substitute for experimental mechanistic evidence.",
            "Structural alerts can be false positives or false negatives.",
            "No quantitative dose-response or exposure assessment.",
        ]

        return MechanisticResult(
            query_smiles=smiles,
            alerts=alerts,
            aop_links=links,
            overall_mechanistic_score=round(score, 4),
            risk_category=risk,
            limitations=limitations,
            evidence=evidence,
            processing_time=time.perf_counter() - start,
        )

    def to_dict(self, result: MechanisticResult) -> Dict[str, Any]:
        return {
            "query_smiles": result.query_smiles,
            "timestamp": result.timestamp.isoformat(),
            "processing_time": result.processing_time,
            "summary": result.summary,
            "overall_mechanistic_score": result.overall_mechanistic_score,
            "risk_category": result.risk_category,
            "alerts": [
                {
                    "alert_id": a.alert_id,
                    "name": a.name,
                    "smarts": a.smarts,
                    "description": a.description,
                    "severity": a.severity,
                    "matched_atoms": a.matched_atoms,
                }
                for a in result.alerts
            ],
            "aop_links": [
                {
                    "aop_id": l.aop_id,
                    "alert_id": l.alert_id,
                    "alert_name": l.alert_name,
                    "mie": l.mie,
                    "key_events": l.key_events,
                    "adverse_outcome": l.adverse_outcome,
                    "ao_category": l.ao_category,
                    "confidence": l.confidence,
                    "evidence_basis": l.evidence_basis,
                }
                for l in result.aop_links
            ],
            "limitations": result.limitations,
            "evidence": [
                {
                    "source": ev.source.value,
                    "record_id": ev.record_id,
                    "url": ev.url,
                    "field": ev.field,
                    "claim": ev.claim,
                    "method": ev.method,
                    "retrieved_at": ev.retrieved_at.isoformat(),
                    "limitations": ev.limitations,
                }
                for ev in result.evidence
            ],
        }
