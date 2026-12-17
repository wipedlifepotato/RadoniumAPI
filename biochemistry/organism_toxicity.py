"""
Organism-specific toxicity prediction (prototype).

Provides species-specific toxicity endpoint estimates (LD50/LC50/NOAEL-like
scores) with simple metabolism-difference adjustments. Results are
MODEL_PREDICTED heuristics for screening/prioritization, not regulatory values.
"""

from __future__ import annotations

import logging
import math
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .models import Provenance, SourceName

logger = logging.getLogger(__name__)


@dataclass
class ToxicityEndpoint:
    name: str
    value: float
    unit: str
    category: str
    confidence: str
    method: str
    notes: str = ""


@dataclass
class OrganismToxicityResult:
    query_smiles: str
    organism: str
    endpoints: List[ToxicityEndpoint]
    metabolism_profile: Dict[str, float]
    metabolism_adjustment: Dict[str, Any]
    structural_alerts: List[Dict[str, str]]
    overall_hazard_score: float
    risk_category: str
    limitations: List[str]
    evidence: List[Provenance] = field(default_factory=list)
    timestamp: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    processing_time: float = 0.0

    @property
    def summary(self) -> Dict[str, Any]:
        return {
            "organism": self.organism,
            "overall_hazard_score": self.overall_hazard_score,
            "risk_category": self.risk_category,
            "n_endpoints": len(self.endpoints),
            "n_structural_alerts": len(self.structural_alerts),
            "processing_time": self.processing_time,
        }


# Species profiles: relative metabolic/physiology factors used for adjustment.
# Values are coarse screening multipliers (not measured PK constants).
SPECIES_PROFILES: Dict[str, Dict[str, Any]] = {
    "Homo sapiens": {
        "common_name": "human",
        "body_weight_kg": 70.0,
        "cyp_phase1": 1.0,
        "ugt_phase2": 1.0,
        "gst_phase2": 1.0,
        "renal_clearance": 1.0,
        "sensitivity_factor": 1.0,
        "notes": "Reference species.",
    },
    "Rattus norvegicus": {
        "common_name": "rat",
        "body_weight_kg": 0.25,
        "cyp_phase1": 1.25,
        "ugt_phase2": 1.20,
        "gst_phase2": 1.10,
        "renal_clearance": 1.15,
        "sensitivity_factor": 1.10,
        "notes": "Higher phase I/II turnover for many substrates; faster clearance.",
    },
    "Mus musculus": {
        "common_name": "mouse",
        "body_weight_kg": 0.025,
        "cyp_phase1": 1.35,
        "ugt_phase2": 1.25,
        "gst_phase2": 1.15,
        "renal_clearance": 1.25,
        "sensitivity_factor": 1.15,
        "notes": "Often faster metabolism than rat; small body size.",
    },
    "Oryctolagus cuniculus": {
        "common_name": "rabbit",
        "body_weight_kg": 2.5,
        "cyp_phase1": 0.95,
        "ugt_phase2": 0.90,
        "gst_phase2": 0.95,
        "renal_clearance": 0.95,
        "sensitivity_factor": 1.0,
        "notes": "Dermal sensitivity often relevant; moderate metabolism.",
    },
    "Canis lupus familiaris": {
        "common_name": "dog",
        "body_weight_kg": 10.0,
        "cyp_phase1": 0.85,
        "ugt_phase2": 0.60,  # limited acetylation/UGT for some classes
        "gst_phase2": 0.95,
        "renal_clearance": 0.90,
        "sensitivity_factor": 1.05,
        "notes": "Lower UGT/acetylation capacity for some xenobiotics.",
    },
    "Danio rerio": {
        "common_name": "zebrafish",
        "body_weight_kg": 0.0005,
        "cyp_phase1": 0.70,
        "ugt_phase2": 0.65,
        "gst_phase2": 0.80,
        "renal_clearance": 0.50,
        "sensitivity_factor": 1.20,
        "notes": "Aquatic model; different ADME and exposure route relevance.",
    },
}

# Simple structural alerts (SMARTS) associated with toxicity concerns.
STRUCTURAL_ALERTS = [
    {"name": "nitro_aromatic", "smarts": "[$(c[N+](=O)[O-])]", "concern": "mutagenicity/bioactivation", "weight": 0.8},
    {"name": "aromatic_amine", "smarts": "[c][NH2]", "concern": "mutagenicity/bioactivation", "weight": 0.7},
    {"name": "epoxide", "smarts": "C1OC1", "concern": "electrophilic DNA/protein reactivity", "weight": 0.9},
    {"name": "acyl_halide", "smarts": "[CX3](=[OX1])[F,Cl,Br,I]", "concern": "acylating reactivity", "weight": 0.9},
    {"name": "michael_acceptor", "smarts": "C=CC(=O)", "concern": "electrophilic Michael addition", "weight": 0.6},
    {"name": "organophosphate", "smarts": "P(=O)(O)(O)O", "concern": "cholinesterase inhibition (class alert)", "weight": 0.7},
    {"name": "phenol", "smarts": "[c][OH]", "concern": "hepatic/skin irritation potential", "weight": 0.2},
    {"name": "halogenated_aromatic", "smarts": "[c][F,Cl,Br,I]", "concern": "persistence/bioaccumulation", "weight": 0.3},
    {"name": "aldehyde", "smarts": "[CX3H1](=O)[#6]", "concern": "protein reactivity", "weight": 0.5},
    {"name": "aniline_nitrogen_mustard_like", "smarts": "N(CCCl)CCCl", "concern": "alkylating toxicity", "weight": 1.0},
]


class OrganismToxicityEngine:
    """Predict organism-specific toxicity endpoints (prototype heuristic)."""

    def __init__(self) -> None:
        self.species_profiles = SPECIES_PROFILES
        self._alert_mols = []
        for alert in STRUCTURAL_ALERTS:
            mol = Chem.MolFromSmarts(alert["smarts"])
            if mol is not None:
                self._alert_mols.append((alert, mol))

    def list_organisms(self) -> List[Dict[str, Any]]:
        return [
            {
                "organism": name,
                **{k: v for k, v in profile.items() if k != "notes"},
                "notes": profile.get("notes", ""),
            }
            for name, profile in self.species_profiles.items()
        ]

    def _normalize_organism(self, organism: str) -> str:
        if organism in self.species_profiles:
            return organism
        org_lower = organism.strip().lower()
        for name, profile in self.species_profiles.items():
            if org_lower == name.lower() or org_lower == profile["common_name"].lower():
                return name
        raise ValueError(f"Unsupported organism: {organism}")

    def _base_descriptors(self, mol: Chem.Mol) -> Dict[str, float]:
        mw = float(Descriptors.MolWt(mol))
        logp = float(Descriptors.MolLogP(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        hbd = float(rdMolDescriptors.CalcNumHBD(mol))
        hba = float(rdMolDescriptors.CalcNumHBA(mol))
        rings = float(rdMolDescriptors.CalcNumRings(mol))
        aromatic_rings = float(rdMolDescriptors.CalcNumAromaticRings(mol))
        rot = float(rdMolDescriptors.CalcNumRotatableBonds(mol))
        heavy = float(mol.GetNumHeavyAtoms())
        return {
            "mw": mw,
            "logp": logp,
            "tpsa": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rings": rings,
            "aromatic_rings": aromatic_rings,
            "rotatable_bonds": rot,
            "heavy_atoms": heavy,
        }

    def _find_alerts(self, mol: Chem.Mol) -> List[Dict[str, str]]:
        hits: List[Dict[str, str]] = []
        for alert, pattern in self._alert_mols:
            if mol.HasSubstructMatch(pattern):
                hits.append({"name": alert["name"], "concern": alert["concern"], "smarts": alert["smarts"]})
        return hits

    def _base_hazard_score(self, desc: Dict[str, float], alerts: List[Dict[str, str]]) -> float:
        # Heuristic 0-1 hazard score (screening only).
        score = 0.15
        logp = desc["logp"]
        mw = desc["mw"]
        # Lipophilicity contribution (very lipophilic or very reactive extremes)
        score += min(0.25, max(0.0, (logp - 1.0) * 0.05))
        # Size/complexity
        score += min(0.15, desc["heavy_atoms"] / 120.0)
        score += min(0.1, desc["aromatic_rings"] * 0.03)
        # Low polarity can increase exposure risk
        if desc["tpsa"] < 40:
            score += 0.05
        # Alert contribution
        alert_weight = 0.0
        alert_names = {a["name"] for a in alerts}
        for alert, _ in self._alert_mols:
            if alert["name"] in alert_names:
                alert_weight += alert["weight"]
        score += min(0.45, alert_weight * 0.15)
        # Small volatile-like molecules get slight inhalation concern but lower systemic persistence
        if mw < 60:
            score -= 0.05
        return float(max(0.0, min(1.0, score)))

    def _metabolism_adjustment(self, desc: Dict[str, float], alerts: List[Dict[str, str]], profile: Dict[str, Any]) -> Dict[str, Any]:
        # Determine whether metabolism is likely to detoxify or bioactivate.
        alert_names = {a["name"] for a in alerts}
        bioactivation = any(
            name in alert_names
            for name in ["nitro_aromatic", "aromatic_amine", "epoxide", "organophosphate", "aniline_nitrogen_mustard_like"]
        )
        detoxifiable = desc["logp"] > 0 or desc["tpsa"] > 20 or any(name in alert_names for name in ["phenol", "aldehyde", "michael_acceptor"])

        cyp = float(profile["cyp_phase1"])
        phase2 = (float(profile["ugt_phase2"]) + float(profile["gst_phase2"])) / 2.0
        clearance = float(profile["renal_clearance"])

        # If bioactivation dominates, higher CYP can increase toxicity (lower LD50).
        # If detox dominates, higher phase2/clearance can reduce toxicity.
        bioact_multiplier = 1.0
        detox_multiplier = 1.0
        if bioactivation:
            bioact_multiplier = 1.0 + (cyp - 1.0) * 0.6
        if detoxifiable:
            detox_multiplier = 1.0 - (phase2 - 1.0) * 0.25 - (clearance - 1.0) * 0.15

        # Overall multiplier applied to LD50 ( >1 means less toxic / higher LD50 ).
        ld50_multiplier = detox_multiplier / max(0.5, bioact_multiplier)
        ld50_multiplier *= 1.0 / float(profile["sensitivity_factor"])
        ld50_multiplier = float(max(0.25, min(2.5, ld50_multiplier)))

        return {
            "bioactivation_likely": bioactivation,
            "detoxification_likely": detoxifiable,
            "cyp_phase1_factor": cyp,
            "phase2_factor": phase2,
            "renal_clearance_factor": clearance,
            "sensitivity_factor": float(profile["sensitivity_factor"]),
            "ld50_multiplier": ld50_multiplier,
            "rationale": (
                "Bioactivation-prone structures are penalized when CYP phase I capacity is higher; "
                "detoxifiable/clearable compounds are credited when phase II/renal clearance is higher."
            ),
        }

    def _category_for_ld50(self, ld50_mgkg: float) -> str:
        # Simple GHS-like oral bins (approximate).
        if ld50_mgkg <= 5:
            return "fatal_if_swallowed (GHS 1-2 approx)"
        if ld50_mgkg <= 50:
            return "toxic_if_swallowed (GHS 3 approx)"
        if ld50_mgkg <= 300:
            return "harmful_if_swallowed (GHS 4 approx)"
        if ld50_mgkg <= 2000:
            return "may_be_harmful (GHS 5 approx)"
        return "low_acute_oral_hazard (approx)"

    def predict(self, smiles: str, organism: str = "Homo sapiens") -> OrganismToxicityResult:
        start = time.perf_counter()
        if smiles is None or not str(smiles).strip():
            raise ValueError("SMILES string is required")
        smiles = str(smiles).strip()
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles}")

        organism = self._normalize_organism(organism)
        profile = self.species_profiles[organism]
        desc = self._base_descriptors(mol)
        alerts = self._find_alerts(mol)
        base_hazard = self._base_hazard_score(desc, alerts)
        adj = self._metabolism_adjustment(desc, alerts, profile)

        # Base oral LD50 estimate (mg/kg) from hazard score: higher hazard -> lower LD50.
        # Map hazard [0,1] to LD50 [5000, 5] mg/kg on log scale.
        base_ld50 = 5000.0 * (10 ** (-3.0 * base_hazard))
        oral_ld50 = float(max(1.0, min(10000.0, base_ld50 * adj["ld50_multiplier"])))

        # Derived endpoints (coarse)
        dermal_ld50 = float(min(20000.0, oral_ld50 * (2.5 if desc["logp"] < 3 else 1.5)))
        inhalation_lc50_mg_l = float(max(0.01, min(20.0, (oral_ld50 / 1000.0) * 0.5)))
        noael = float(max(0.1, oral_ld50 / 100.0))

        endpoints = [
            ToxicityEndpoint(
                name="oral_ld50",
                value=round(oral_ld50, 2),
                unit="mg/kg",
                category=self._category_for_ld50(oral_ld50),
                confidence="low",
                method="descriptor_alert_heuristic_with_metabolism_adjustment",
                notes="Screening estimate only; not for regulatory use.",
            ),
            ToxicityEndpoint(
                name="dermal_ld50",
                value=round(dermal_ld50, 2),
                unit="mg/kg",
                category="screening_estimate",
                confidence="low",
                method="oral_ld50_extrapolation",
                notes="Coarse extrapolation from oral estimate.",
            ),
            ToxicityEndpoint(
                name="inhalation_lc50",
                value=round(inhalation_lc50_mg_l, 3),
                unit="mg/L (4h, approx)",
                category="screening_estimate",
                confidence="low",
                method="oral_ld50_extrapolation",
                notes="Coarse extrapolation; route-specific data required.",
            ),
            ToxicityEndpoint(
                name="noael_estimate",
                value=round(noael, 3),
                unit="mg/kg/day",
                category="screening_estimate",
                confidence="low",
                method="ld50_division_heuristic",
                notes="Very coarse chronic estimate; use dedicated models/data.",
            ),
        ]

        overall = float(max(0.0, min(1.0, 1.0 - (math.log10(oral_ld50) / math.log10(5000.0)))))
        if overall >= 0.75:
            risk = "high"
        elif overall >= 0.45:
            risk = "moderate"
        elif overall >= 0.2:
            risk = "low"
        else:
            risk = "very_low"

        evidence = [
            Provenance(
                source=SourceName.PREDICTION,
                record_id="organism_toxicity_heuristic_v1",
                url="",
                field="organism_specific_toxicity",
                claim=f"Predicted organism-specific toxicity for {organism}",
                method="descriptor_alert_heuristic_with_metabolism_adjustment",
                retrieved_at=datetime.now(timezone.utc),
                limitations=[
                    "Prototype screening model; not validated for regulatory decisions.",
                    "LD50/LC50/NOAEL are heuristic estimates, not experimental values.",
                    "Metabolism adjustment uses coarse species factors, not individual PK.",
                ],
            )
        ]

        limitations = [
            "Screening/prototype estimate only; not a substitute for experimental or regulatory data.",
            "Species metabolism differences are represented by coarse factors.",
            "Does not account for formulation, exposure route specifics, or individual variability.",
        ]

        return OrganismToxicityResult(
            query_smiles=smiles,
            organism=organism,
            endpoints=endpoints,
            metabolism_profile={k: float(v) for k, v in profile.items() if isinstance(v, (int, float))},
            metabolism_adjustment=adj,
            structural_alerts=alerts,
            overall_hazard_score=round(overall, 4),
            risk_category=risk,
            limitations=limitations,
            evidence=evidence,
            processing_time=time.perf_counter() - start,
        )

    def compare(self, smiles: str, organisms: Optional[List[str]] = None) -> Dict[str, Any]:
        if organisms is None:
            organisms = list(self.species_profiles.keys())
        results = []
        for org in organisms:
            results.append(self.predict(smiles, org))
        # sort by most sensitive (lowest LD50)
        def oral_ld50(res: OrganismToxicityResult) -> float:
            for ep in res.endpoints:
                if ep.name == "oral_ld50":
                    return ep.value
            return float("inf")
        results_sorted = sorted(results, key=oral_ld50)
        return {
            "query_smiles": results_sorted[0].query_smiles if results_sorted else smiles,
            "organisms_compared": [r.organism for r in results_sorted],
            "most_sensitive_organism": results_sorted[0].organism if results_sorted else None,
            "least_sensitive_organism": results_sorted[-1].organism if results_sorted else None,
            "results": [self._result_to_dict(r) for r in results_sorted],
        }

    def _result_to_dict(self, result: OrganismToxicityResult) -> Dict[str, Any]:
        return {
            "query_smiles": result.query_smiles,
            "organism": result.organism,
            "timestamp": result.timestamp.isoformat(),
            "processing_time": result.processing_time,
            "summary": result.summary,
            "endpoints": [e.__dict__ for e in result.endpoints],
            "metabolism_profile": result.metabolism_profile,
            "metabolism_adjustment": result.metabolism_adjustment,
            "structural_alerts": result.structural_alerts,
            "overall_hazard_score": result.overall_hazard_score,
            "risk_category": result.risk_category,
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
