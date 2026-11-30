"""Mathematical models for Stage 4.0 FBA/CBM core.

No invented biomass/exchange reactions, no invented flux bounds, no invented compartments.
"""
from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Any, Dict, List, Optional

from pydantic import BaseModel, Field


def utcnow() -> datetime:
    return datetime.now(timezone.utc)


class SolverStatus(str, Enum):
    OPTIMAL = "OPTIMAL"
    INFEASIBLE = "INFEASIBLE"
    UNBOUNDED = "UNBOUNDED"
    INFEASIBLE_OR_UNBOUNDED = "INFEASIBLE_OR_UNBOUNDED"
    TIME_LIMIT = "TIME_LIMIT"
    ERROR = "ERROR"
    INSUFFICIENT_DATA = "INSUFFICIENT_DATA"


class BoundSource(str, Enum):
    USER_DEFINED = "USER_DEFINED"
    CURATED = "CURATED"
    DEFAULT_DISABLED = "DEFAULT_DISABLED"  # explicit diagnostic placeholder, never silent


class BoundProvenance(BaseModel):
    reaction_id: str
    lower_bound: Optional[float] = None
    upper_bound: Optional[float] = None
    source: BoundSource
    reason: str
    provenance: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class FBAMetabolite(BaseModel):
    id: str
    name: Optional[str] = None
    compartment: Optional[str] = None
    formula: Optional[str] = None
    charge: Optional[int] = None
    source_ids: Dict[str, str] = Field(default_factory=dict)
    provenance: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class FBAReaction(BaseModel):
    id: str
    name: str = ""
    equation: str = ""
    metabolites: Dict[str, float] = Field(default_factory=dict)  # stoich coefficients
    lower_bound: Optional[float] = None
    upper_bound: Optional[float] = None
    direction: str = "UNKNOWN"
    reversibility: str = "UNKNOWN"
    source: str = ""
    provenance: List[Dict[str, Any]] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    excluded: bool = False
    exclusion_reason: Optional[str] = None


class FBAObjectiveTerm(BaseModel):
    reaction_id: str
    coefficient: float = 1.0


class FBAObjective(BaseModel):
    direction: str = "maximize"  # maximize|minimize
    terms: List[FBAObjectiveTerm] = Field(default_factory=list)


class FBAModel(BaseModel):
    model_id: str
    organism_id: Optional[str] = None
    build_id: Optional[str] = None
    version: Optional[int] = None
    metabolites: List[FBAMetabolite] = Field(default_factory=list)
    reactions: List[FBAReaction] = Field(default_factory=list)
    objective: Optional[FBAObjective] = None
    bound_provenance: List[BoundProvenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    provenance: List[Dict[str, Any]] = Field(default_factory=list)
    created_at: datetime = Field(default_factory=utcnow)


class FBAMatrix(BaseModel):
    model_id: str
    metabolite_ids: List[str] = Field(default_factory=list)
    reaction_ids: List[str] = Field(default_factory=list)
    # sparse triplets: (row, col, value)
    entries: List[List[float]] = Field(default_factory=list)
    shape: List[int] = Field(default_factory=list)  # [m, n]
    rank: Optional[int] = None
    nnz: int = 0
    limitations: List[str] = Field(default_factory=list)


class FBAValidationIssue(BaseModel):
    severity: str  # error|warning|info
    code: str
    message: str
    reaction_id: Optional[str] = None
    metabolite_id: Optional[str] = None
    details: Dict[str, Any] = Field(default_factory=dict)


class FBAValidationResult(BaseModel):
    model_id: str
    valid: bool
    can_run_fba: bool
    issues: List[FBAValidationIssue] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    stats: Dict[str, Any] = Field(default_factory=dict)


class FBAFlux(BaseModel):
    reaction_id: str
    flux: float
    lower_bound: Optional[float] = None
    upper_bound: Optional[float] = None
    at_lower_bound: bool = False
    at_upper_bound: bool = False


class FBAResult(BaseModel):
    model_id: str
    status: SolverStatus
    objective_value: Optional[float] = None
    objective: Optional[FBAObjective] = None
    fluxes: List[FBAFlux] = Field(default_factory=list)
    n_variables: int = 0
    n_constraints: int = 0
    solve_time_seconds: float = 0.0
    solver: str = "scipy-highs"
    limitations: List[str] = Field(default_factory=list)
    excluded_reactions: List[Dict[str, Any]] = Field(default_factory=list)
    bound_provenance: List[BoundProvenance] = Field(default_factory=list)
    provenance: List[Dict[str, Any]] = Field(default_factory=list)


class FVAInterval(BaseModel):
    reaction_id: str
    minimum: Optional[float] = None
    maximum: Optional[float] = None
    status_min: SolverStatus = SolverStatus.ERROR
    status_max: SolverStatus = SolverStatus.ERROR
    fixed: bool = False
    variable: bool = False
    zero: bool = False
    unbounded: bool = False


class FVAResult(BaseModel):
    model_id: str
    status: SolverStatus
    fraction_of_optimum: float = 1.0
    tolerance: float = 1e-9
    objective_value: Optional[float] = None
    intervals: List[FVAInterval] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    solve_time_seconds: float = 0.0
    solver: str = "scipy-highs"


class FBAAnalysisResult(BaseModel):
    fba: Optional[FBAResult] = None
    fva: Optional[FVAResult] = None
    validation: Optional[FBAValidationResult] = None


class FBARequest(BaseModel):
    organism_id: Optional[str] = None
    build_id: Optional[str] = None
    version: Optional[int] = None
    reactions: List[Dict[str, Any]] = Field(default_factory=list)  # synthetic/direct input
    objective: Optional[FBAObjective] = None
    bounds: Dict[str, Dict[str, Any]] = Field(default_factory=dict)  # reaction_id -> {lower_bound, upper_bound, source, reason}
    include_reactions: Optional[List[str]] = None
    exclude_reactions: Optional[List[str]] = None
    fraction_of_optimum: float = 1.0
    tolerance: float = 1e-9
    max_fva_reactions: int = 200
    diagnostic_bounds: bool = False  # only allows USER_DEFINED bounds; never auto-fills unknowns

class FBAStoredResult(BaseModel):
    id: str
    kind: str  # fba|fva|validation|matrix|model
    created_at: datetime = Field(default_factory=utcnow)
    request: Dict[str, Any] = Field(default_factory=dict)
    result: Dict[str, Any] = Field(default_factory=dict)
