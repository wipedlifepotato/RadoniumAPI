"""Data models for the biochemistry subsystem.

Important distinction: IDENTIFIED belongs to *structure identity* claims
(e.g. equal InChIKey).  It is never used as evidence that a biochemical
reaction or pathway exists in a cell.
"""
from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, Field, computed_field


def utcnow() -> datetime:
    return datetime.now(timezone.utc)


class SourceName(str, Enum):
    KEGG = "KEGG"
    RHEA = "Rhea"
    UNIPROT = "UniProt"
    CHEBI = "ChEBI"
    PREDICTION = "Prediction"


class Capability(str, Enum):
    PATHWAYS = "pathways"
    REACTIONS = "reactions"
    COMPOUNDS = "compounds"
    CLASSIFICATION = "classification"
    PROTEINS = "proteins"


# Never attribute data to a source that does not curate it.
SOURCE_CAPABILITIES: Dict[SourceName, frozenset] = {
    SourceName.KEGG: frozenset(
        {Capability.COMPOUNDS, Capability.REACTIONS, Capability.PATHWAYS}
    ),
    SourceName.RHEA: frozenset({Capability.REACTIONS, Capability.COMPOUNDS}),
    SourceName.UNIPROT: frozenset({Capability.PROTEINS}),
    SourceName.CHEBI: frozenset(
        {Capability.COMPOUNDS, Capability.CLASSIFICATION}
    ),
}


class EvidenceStatus(str, Enum):
    EXPERIMENTALLY_CONFIRMED = "EXPERIMENTALLY_CONFIRMED"
    DATABASE_CURATED = "DATABASE_CURATED"
    MODEL_PREDICTED = "MODEL_PREDICTED"
    HYPOTHETICAL = "HYPOTHETICAL"
    UNKNOWN = "UNKNOWN"
    # Structure identity only: InChIKey / canonical SMILES equality with a
    # database record.  This is NOT evidence for a biochemical assertion.
    IDENTIFIED = "IDENTIFIED"


class EquationDirection(str, Enum):
    """Reaction equation notation, not metabolic flux direction."""

    LEFT_TO_RIGHT = "LEFT_TO_RIGHT"
    RIGHT_TO_LEFT = "RIGHT_TO_LEFT"
    BIDIRECTIONAL = "BIDIRECTIONAL"
    UNKNOWN = "UNKNOWN"


class PhysiologicalDirection(str, Enum):
    """Physiological direction asserted for a specific protein/reaction."""

    LEFT_TO_RIGHT = "LEFT_TO_RIGHT"
    RIGHT_TO_LEFT = "RIGHT_TO_LEFT"
    UNKNOWN = "UNKNOWN"


class CompoundRole(str, Enum):
    """Legacy coarse role kept for backward compatibility with Stage 2/3.2."""

    SUBSTRATE = "substrate"
    PRODUCT = "product"
    BOTH = "both"
    UNKNOWN = "unknown"


class ParticipantRole(str, Enum):
    """Confirmed participant role; UNKNOWN when evidence is insufficient."""

    MAIN_SUBSTRATE = "MAIN_SUBSTRATE"
    MAIN_PRODUCT = "MAIN_PRODUCT"
    COFACTOR = "COFACTOR"
    COSUBSTRATE = "COSUBSTRATE"
    CARRIER = "CARRIER"
    ION = "ION"
    UNKNOWN = "UNKNOWN"


class OrganismReactionAssociationStatus(str, Enum):
    """Derived association status for one organism-reaction link."""

    DIRECT_ORGANISM_ANNOTATION = "DIRECT_ORGANISM_ANNOTATION"
    UNIPROT_ORGANISM_EVIDENCE = "UNIPROT_ORGANISM_EVIDENCE"
    REFERENCE_ONLY = "REFERENCE_ONLY"
    INFERRED_ASSOCIATION = "INFERRED_ASSOCIATION"
    UNKNOWN = "UNKNOWN"


class OrganismBuildStatus(str, Enum):
    BUILDING = "BUILDING"
    COMPLETE = "COMPLETE"
    FAILED = "FAILED"


class PathwayDirection(str, Enum):
    BIOSYNTHESIS = "biosynthesis"
    DEGRADATION = "degradation"
    BIDIRECTIONAL = "bidirectional"
    UNKNOWN = "unknown"


class Provenance(BaseModel):
    """Origin of one concrete assertion, not of the whole result object."""

    source: SourceName
    record_id: str
    url: str
    field: str
    claim: str
    method: str
    retrieved_at: datetime = Field(default_factory=utcnow)
    eco_codes: List[str] = Field(default_factory=list)
    raw_excerpt: Optional[str] = None
    limitations: List[str] = Field(default_factory=list)


class EvidenceClaim(BaseModel):
    """One claim with its own evidence level and provenance."""

    claim: str
    status: EvidenceStatus
    provenance: List[Provenance] = Field(default_factory=list)
    note: Optional[str] = None


class CompoundHit(BaseModel):
    """A database record found for the queried compound."""

    source: SourceName
    record_id: str
    name: str
    url: str
    formula: Optional[str] = None
    smiles: Optional[str] = None
    inchikey: Optional[str] = None
    match_method: str
    identification_status: EvidenceStatus = EvidenceStatus.UNKNOWN
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class IdentifiedCompound(BaseModel):
    """Structure identification, deliberately separate from biochemistry."""

    query: str
    query_kind: str  # "smiles" or "name"
    canonical_smiles: Optional[str] = None
    inchikey: Optional[str] = None
    formula: Optional[str] = None
    molecular_weight: Optional[float] = None
    hits: List[CompoundHit] = Field(default_factory=list)
    # Name lookup can return several different structures.  In that case no
    # single structure is selected silently.
    ambiguous: bool = False
    candidates: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)

    @computed_field
    @property
    def identified(self) -> bool:
        return any(
            hit.identification_status is EvidenceStatus.IDENTIFIED
            for hit in self.hits
        )


class StoichiometricItem(BaseModel):
    compound_id: str
    name: Optional[str] = None
    coefficient: float = 1.0
    role: CompoundRole = CompoundRole.UNKNOWN
    source: SourceName
    # Stage 3.3 additive fields; old records remain valid.
    participant_role: ParticipantRole = ParticipantRole.UNKNOWN
    role_evidence: List["EvidenceClaim"] = Field(default_factory=list)
    role_provenance: List[Provenance] = Field(default_factory=list)
    role_limitations: List[str] = Field(default_factory=list)


class EnzymaticClaim(BaseModel):
    """Catalytic assertion for one protein, with its own ECO codes."""

    ec_number: str
    reaction_equation: str
    physiological_direction: PhysiologicalDirection = PhysiologicalDirection.UNKNOWN
    status: EvidenceStatus = EvidenceStatus.UNKNOWN
    rhea_ids: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)


class EnzymeRecord(BaseModel):
    accession: str
    name: str
    organism: str
    ec_numbers: List[str] = Field(default_factory=list)
    sequence_length: Optional[int] = None
    url: str
    # Entry-level status.  It is deliberately separate from the evidence level
    # of each catalytic claim.
    reviewed: bool = False
    catalytic_claims: List[EnzymaticClaim] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class BiochemicalReaction(BaseModel):
    id: str
    source: SourceName
    name: str
    equation: str
    definition: Optional[str] = None
    # Diagnostic state of the original equation.  Unknown coefficients are
    # never silently converted to 1.0.
    equation_complete: bool = True
    equation_warnings: List[str] = Field(default_factory=list)
    equation_errors: List[str] = Field(default_factory=list)
    unknown_coefficients: List[str] = Field(default_factory=list)
    substrates: List[StoichiometricItem] = Field(default_factory=list)
    products: List[StoichiometricItem] = Field(default_factory=list)
    cofactors: List[str] = Field(default_factory=list)
    rhea_reactions: List[Dict[str, Any]] = Field(default_factory=list)
    comparisons: List[Dict[str, Any]] = Field(default_factory=list)
    ec_numbers: List[str] = Field(default_factory=list)
    # Rhea / KEGG arrow notation.  Explicitly NOT metabolic flux direction.
    equation_direction: EquationDirection = EquationDirection.UNKNOWN
    # Only filled from a curated statement about physiology (e.g. UniProt
    # physiologicalReactions); UNKNOWN when such a statement is absent.
    physiological_direction: PhysiologicalDirection = PhysiologicalDirection.UNKNOWN
    physiological_claims: List[EvidenceClaim] = Field(default_factory=list)
    enzymes: List[EnzymeRecord] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class PathwayRecord(BaseModel):
    id: str
    name: str
    source: SourceName
    description: Optional[str] = None
    scope: str = "reference"  # KEGG map modules are organism-independent
    reactions: List[BiochemicalReaction] = Field(default_factory=list)
    # TOPOLOGICAL | CYCLIC | AMBIGUOUS | UNRESOLVED
    reaction_order_status: str = "TOPOLOGICAL"
    cycle_nodes: List[str] = Field(default_factory=list)
    intermediates: List[str] = Field(default_factory=list)
    target_role: CompoundRole = CompoundRole.UNKNOWN
    direction: PathwayDirection = PathwayDirection.UNKNOWN
    direction_claims: List[EvidenceClaim] = Field(default_factory=list)
    organism_claims: List[EvidenceClaim] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class SourceStatus(BaseModel):
    source: SourceName
    enabled: bool
    available: bool
    detail: str
    checked_at: datetime = Field(default_factory=utcnow)
    cached_records: int = 0


class Organism(BaseModel):
    organism_id: str
    scientific_name: str
    taxonomy_id: Optional[int] = None
    kegg_organism_code: Optional[str] = None
    source: SourceName = SourceName.KEGG
    url: Optional[str] = None
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class OrganismEvidence(BaseModel):
    """Single organism-reaction evidence record; statuses are not exclusive."""

    organism_id: str
    reaction_id: str
    status: OrganismReactionAssociationStatus
    claim: str
    evidence_status: EvidenceStatus = EvidenceStatus.UNKNOWN
    source: SourceName
    record_id: str
    url: str
    eco_codes: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class OrganismProteinLink(BaseModel):
    organism_id: str
    reaction_id: str
    accession: str
    name: str
    ec_numbers: List[str] = Field(default_factory=list)
    reviewed: bool = False
    source: SourceName = SourceName.UNIPROT
    url: str
    claim: str
    evidence_status: EvidenceStatus = EvidenceStatus.UNKNOWN
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class OrganismReaction(BaseModel):
    """Organism-associated reaction record with preserved provenance."""

    reaction_id: str
    source: SourceName
    source_record_ids: Dict[str, str] = Field(default_factory=dict)
    kegg_reaction_id: Optional[str] = None
    rhea_reaction_id: Optional[str] = None
    name: str
    equation: str
    equation_direction: EquationDirection = EquationDirection.UNKNOWN
    reversibility: str = "UNKNOWN"
    organism_id: str
    organism_association_status: OrganismReactionAssociationStatus = (
        OrganismReactionAssociationStatus.UNKNOWN
    )
    organism_evidence: List[OrganismEvidence] = Field(default_factory=list)
    substrates: List[StoichiometricItem] = Field(default_factory=list)
    products: List[StoichiometricItem] = Field(default_factory=list)
    ec_numbers: List[str] = Field(default_factory=list)
    proteins: List[OrganismProteinLink] = Field(default_factory=list)
    evidence: List[EvidenceClaim] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    balance: Dict[str, Any] = Field(default_factory=dict)


class OrganismNetworkBuild(BaseModel):
    organism_id: str
    build_id: str
    status: OrganismBuildStatus
    version: int
    started_at: datetime
    finished_at: Optional[datetime] = None
    source_versions: Dict[str, Any] = Field(default_factory=dict)
    parameters: Dict[str, Any] = Field(default_factory=dict)
    limitations: List[str] = Field(default_factory=list)
    counts: Dict[str, int] = Field(default_factory=dict)


class OrganismNetworkQuality(BaseModel):
    organism_id: str
    build_id: str
    version: int
    reaction_count: int = 0
    metabolite_count: int = 0
    association_status_counts: Dict[str, int] = Field(default_factory=dict)
    balance_status_counts: Dict[str, int] = Field(default_factory=dict)
    unknown_participant_roles: int = 0
    limitations: List[str] = Field(default_factory=list)


class CobraReadyMetabolite(BaseModel):
    id: str
    name: Optional[str] = None
    compartment: Optional[str] = None
    formula: Optional[str] = None
    charge: Optional[int] = None
    sources: List[str] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class CobraReadyReaction(BaseModel):
    id: str
    name: str
    equation: str
    metabolites: Dict[str, float] = Field(default_factory=dict)
    lower_bound: Optional[float] = None
    upper_bound: Optional[float] = None
    reversibility: str = "UNKNOWN"
    gene_reaction_rule: Optional[str] = None
    compartments: List[str] = Field(default_factory=list)
    sources: List[str] = Field(default_factory=list)
    organism_id: str
    limitations: List[str] = Field(default_factory=list)


class CobraReadyModel(BaseModel):
    """Internal COBRApy-ready data shape; no FBA and no invented values."""

    organism_id: str
    build_id: str
    version: int
    metabolites: List[CobraReadyMetabolite] = Field(default_factory=list)
    reactions: List[CobraReadyReaction] = Field(default_factory=list)
    compartments: List[str] = Field(default_factory=list)
    sources: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
