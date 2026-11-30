"""Integration service for Stage 4.0 FBA core."""
from __future__ import annotations

import uuid
from typing import Any, Dict, List, Optional

from .analysis import run_fba, run_fva
from .constraints import apply_bounds, validate_bounds
from .matrix import build_stoichiometric_matrix
from .models import (
    BoundProvenance,
    FBAObjective,
    FBAMetabolite,
    FBAModel,
    FBAReaction,
    FBARequest,
    FBAResult,
    FBAValidationIssue,
    FBAValidationResult,
    FVAResult,
    SolverStatus,
)


class FBAService:
    def __init__(self, organism_store=None):
        self.organism_store = organism_store
        self._results: Dict[str, Dict[str, Any]] = {}
        self._max_results = 50

    def _store_result(self, kind: str, request: FBARequest, result: Any) -> str:
        rid = str(uuid.uuid4())
        payload = result.model_dump(mode="json") if hasattr(result, "model_dump") else result
        self._results[rid] = {
            "id": rid,
            "kind": kind,
            "created_at": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
            "request": request.model_dump(mode="json"),
            "result": payload,
        }
        while len(self._results) > self._max_results:
            oldest = next(iter(self._results))
            self._results.pop(oldest, None)
        return rid

    def get_result(self, result_id: str) -> Optional[Dict[str, Any]]:
        return self._results.get(result_id)

    def build_model(self, request: FBARequest) -> FBAModel:
        if request.reactions:
            return self._model_from_reactions(request)
        if request.organism_id:
            return self._model_from_organism(request)
        raise ValueError("FBA request must include reactions or organism_id")

    def _model_from_reactions(self, request: FBARequest) -> FBAModel:
        model_id = str(uuid.uuid4())
        metabolites: Dict[str, FBAMetabolite] = {}
        reactions: List[FBAReaction] = []
        for rx in request.reactions:
            rid = str(rx.get("id") or rx.get("reaction_id") or "").strip()
            if not rid:
                continue
            mets = rx.get("metabolites") or {}
            norm_mets: Dict[str, float] = {}
            for k, v in mets.items():
                try:
                    coeff = float(v)
                except Exception:
                    # unknown/invalid coefficient -> mark reaction excluded later via validation
                    norm_mets[str(k)] = float('nan')
                else:
                    norm_mets[str(k)] = coeff
                mid = str(k)
                if mid not in metabolites:
                    metabolites[mid] = FBAMetabolite(id=mid, compartment=rx.get("compartment"), source_ids={}, limitations=["metabolite created from synthetic/request input"])
            reactions.append(FBAReaction(
                id=rid,
                name=str(rx.get("name") or rid),
                equation=str(rx.get("equation") or ""),
                metabolites=norm_mets,
                lower_bound=rx.get("lower_bound"),
                upper_bound=rx.get("upper_bound"),
                direction=str(rx.get("direction") or rx.get("equation_direction") or "UNKNOWN"),
                reversibility=str(rx.get("reversibility") or "UNKNOWN"),
                source=str(rx.get("source") or "synthetic"),
                provenance=rx.get("provenance") or [],
                limitations=rx.get("limitations") or [],
            ))
        model = FBAModel(model_id=model_id, reactions=reactions, metabolites=list(metabolites.values()), objective=request.objective, limitations=["synthetic/request-built model; not a curated organism model unless explicitly sourced"])
        self._normalize_model(model, request)
        return model

    def _model_from_organism(self, request: FBARequest) -> FBAModel:
        if self.organism_store is None:
            raise ValueError("organism_store is required for organism_id FBA")
        payload = self.organism_store.get_network_export(request.organism_id, build_id=request.build_id)
        if payload is None:
            raise ValueError(f"No active organism build for {request.organism_id}")
        build = payload["build"]
        if request.version is not None and int(build.get("version", -1)) != int(request.version):
            raise ValueError(f"Requested build version {request.version} not active for organism {request.organism_id}")
        reactions: List[FBAReaction] = []
        metabolites: Dict[str, FBAMetabolite] = {}
        excluded_reasons: Dict[str, str] = {}
        for r in payload.get("reactions", []):
            rid = str(r.get("reaction_id") or r.get("id"))
            mets: Dict[str, float] = {}
            unknown_coeff = False
            for p in r.get("substrates", []):
                cid = str(p.get("compound_id"))
                coeff = p.get("coefficient")
                if coeff is None:
                    unknown_coeff = True
                else:
                    mets[cid] = mets.get(cid, 0.0) - float(coeff)
                self._ensure_metabolite(metabolites, cid, payload)
            for p in r.get("products", []):
                cid = str(p.get("compound_id"))
                coeff = p.get("coefficient")
                if coeff is None:
                    unknown_coeff = True
                else:
                    mets[cid] = mets.get(cid, 0.0) + float(coeff)
                self._ensure_metabolite(metabolites, cid, payload)

            rxn = FBAReaction(
                id=rid,
                name=str(r.get("name") or rid),
                equation=str(r.get("equation") or ""),
                metabolites=mets,
                lower_bound=None,
                upper_bound=None,
                direction=str(r.get("equation_direction") or "UNKNOWN"),
                reversibility=str(r.get("reversibility") or "UNKNOWN"),
                source=str(r.get("source") or ""),
                provenance=r.get("provenance") or [],
                limitations=list(r.get("limitations") or []),
            )
            if unknown_coeff or not str(r.get("equation", "")).strip():
                rxn.excluded = True
                rxn.exclusion_reason = "incomplete stoichiometry/unknown coefficient"
            # conservative direction handling: UNKNOWN remains unknown, no auto reverse
            reactions.append(rxn)

        model = FBAModel(
            model_id=str(uuid.uuid4()),
            organism_id=request.organism_id,
            build_id=build.get("build_id"),
            version=build.get("version"),
            metabolites=list(metabolites.values()),
            reactions=reactions,
            objective=request.objective,
            limitations=[
                "Organism FBA model built from stored organism network; not all reactions may be solvable without explicit bounds",
                "UNKNOWN direction reactions are not treated as reversible",
            ] + list(build.get("limitations") or []),
            provenance=[{"source": "organism_store", "build_id": build.get("build_id"), "organism_id": request.organism_id}],
        )
        self._normalize_model(model, request)
        return model

    def _ensure_metabolite(self, metabolites: Dict[str, FBAMetabolite], cid: str, payload: Dict[str, Any]) -> None:
        if cid in metabolites:
            return
        comp = next((c for c in payload.get("compounds", []) if str(c.get("compound_id")) == cid), None)
        metabolites[cid] = FBAMetabolite(
            id=cid,
            name=(comp or {}).get("name"),
            compartment=None,
            formula=(comp or {}).get("formula"),
            charge=(comp or {}).get("charge"),
            source_ids=(comp or {}).get("source_ids") or {},
            provenance=(comp or {}).get("provenance") or [],
            limitations=(comp or {}).get("limitations") or ["compartment unknown"],
        )

    def _normalize_model(self, model: FBAModel, request: FBARequest) -> None:
        include = set(request.include_reactions or [])
        exclude = set(request.exclude_reactions or [])
        for rxn in model.reactions:
            if include and rxn.id not in include:
                rxn.excluded = True
                rxn.exclusion_reason = rxn.exclusion_reason or "not in include_reactions"
            if rxn.id in exclude:
                rxn.excluded = True
                rxn.exclusion_reason = "explicitly excluded"
            # sanitize NaN/inf coefficients
            for k, v in list(rxn.metabolites.items()):
                try:
                    fv = float(v)
                except Exception:
                    rxn.excluded = True
                    rxn.exclusion_reason = "invalid stoichiometric coefficient"
                    continue
                if fv != fv or fv in (float('inf'), float('-inf')):
                    rxn.excluded = True
                    rxn.exclusion_reason = "non-finite stoichiometric coefficient"
                rxn.metabolites[k] = fv
        bp, issues = apply_bounds(model, request.bounds, diagnostic_bounds=request.diagnostic_bounds)
        model.bound_provenance.extend(bp)
        for issue in issues:
            if issue.severity == "warning":
                model.limitations.append(f"{issue.code}:{issue.reaction_id}:{issue.message}")

    def validate_raw(self, request: FBARequest) -> FBAValidationResult:
        model = self.build_model(request)
        issues: List[FBAValidationIssue] = []
        S, matrix, mat_issues = build_stoichiometric_matrix(model)
        issues.extend(mat_issues)
        issues.extend(validate_bounds(model))
        active = [r for r in model.reactions if not r.excluded]
        # objective checks
        can_run = True
        if not active:
            can_run = False
            issues.append(FBAValidationIssue(severity="error", code="NO_ACTIVE_REACTIONS", message="No active reactions available for FBA"))
        obj = model.objective or request.objective
        if obj is None or not obj.terms:
            can_run = False
            issues.append(FBAValidationIssue(severity="error", code="MISSING_OBJECTIVE", message="Objective is required for FBA"))
        else:
            active_ids = {r.id for r in active}
            for term in obj.terms:
                if term.reaction_id not in active_ids:
                    can_run = False
                    issues.append(FBAValidationIssue(severity="error", code="OBJECTIVE_REACTION_MISSING", message=f"Objective reaction {term.reaction_id} is not active/available", reaction_id=term.reaction_id))
        # unknown bounds already excluded; can run only if objective reactions have bounds and model is not empty
        if any(i.severity == "error" for i in issues):
            can_run = False
        valid = not any(i.severity == "error" for i in issues)
        return FBAValidationResult(
            model_id=model.model_id,
            valid=valid,
            can_run_fba=can_run,
            issues=issues,
            limitations=model.limitations,
            stats={
                "metabolites": len(model.metabolites),
                "reactions": len(model.reactions),
                "active_reactions": len(active),
                "excluded_reactions": len([r for r in model.reactions if r.excluded]),
                "matrix_shape": matrix.shape,
                "nnz": matrix.nnz,
            },
        )

    def validate(self, request: FBARequest) -> FBAValidationResult:
        result = self.validate_raw(request)
        rid = self._store_result("validation", request, result)
        result.limitations.append(f"result_id:{rid}")
        return result

    def matrix(self, request: FBARequest):
        model = self.build_model(request)
        _, matrix, issues = build_stoichiometric_matrix(model)
        if issues:
            matrix.limitations.extend([f"{i.code}:{i.reaction_id or ''}:{i.message}" for i in issues])
        payload = {"model": model.model_dump(mode="json"), "matrix": matrix.model_dump(mode="json")}
        payload["result_id"] = self._store_result("matrix", request, payload)
        return payload

    def run(self, request: FBARequest) -> FBAResult:
        model = self.build_model(request)
        validation = self.validate_raw(request)
        S, _, _ = build_stoichiometric_matrix(model)
        active = [r for r in model.reactions if not r.excluded]
        reaction_ids = [r.id for r in active]
        bounds = [(r.lower_bound, r.upper_bound) for r in active]
        excluded = [{"reaction_id": r.id, "reason": r.exclusion_reason, "limitations": r.limitations} for r in model.reactions if r.excluded]
        blocking_exclusions = [
            e for e in excluded
            if e.get("reason") in {
                "missing explicit flux bounds",
                "invalid stoichiometric coefficient",
                "incomplete stoichiometry/unknown coefficient",
                "non-finite stoichiometric coefficient",
            }
        ]
        if not validation.can_run_fba or blocking_exclusions:
            lims = model.limitations + [i.message for i in validation.issues if i.severity == "error"]
            if blocking_exclusions:
                lims.append("Model contains reactions excluded due to missing/invalid required data; FBA result would be misleading")
            result = FBAResult(
                model_id=model.model_id,
                status=SolverStatus.INSUFFICIENT_DATA,
                objective=request.objective,
                n_variables=len(reaction_ids),
                n_constraints=S.shape[0],
                solve_time_seconds=0.0,
                limitations=lims,
                excluded_reactions=excluded,
                bound_provenance=model.bound_provenance,
                provenance=model.provenance,
            )
        else:
            result = run_fba(model.model_id, S, reaction_ids, bounds, request.objective, tolerance=request.tolerance, limitations=model.limitations, excluded_reactions=excluded, bound_provenance=model.bound_provenance, provenance=model.provenance)
        rid = self._store_result("fba", request, result)
        result.limitations.append(f"result_id:{rid}")
        return result

    def fva(self, request: FBARequest) -> FVAResult:
        model = self.build_model(request)
        S, _, _ = build_stoichiometric_matrix(model)
        active = [r for r in model.reactions if not r.excluded]
        reaction_ids = [r.id for r in active]
        bounds = [(r.lower_bound, r.upper_bound) for r in active]
        excluded = [{"reaction_id": r.id, "reason": r.exclusion_reason} for r in model.reactions if r.excluded]
        base = run_fba(model.model_id, S, reaction_ids, bounds, request.objective, tolerance=request.tolerance, limitations=model.limitations, excluded_reactions=excluded, bound_provenance=model.bound_provenance, provenance=model.provenance)
        if base.status != SolverStatus.OPTIMAL:
            result = FVAResult(model_id=model.model_id, status=SolverStatus.INSUFFICIENT_DATA, fraction_of_optimum=request.fraction_of_optimum, tolerance=request.tolerance, objective_value=base.objective_value, intervals=[], limitations=base.limitations + ["FVA requires optimal base FBA"], solve_time_seconds=base.solve_time_seconds)
            rid = self._store_result("fva", request, result)
            result.limitations.append(f"result_id:{rid}")
            return result
        result = run_fva(model.model_id, S, reaction_ids, bounds, request.objective, base, fraction_of_optimum=request.fraction_of_optimum, tolerance=request.tolerance, max_reactions=request.max_fva_reactions)
        rid = self._store_result("fva", request, result)
        result.limitations.append(f"result_id:{rid}")
        return result
