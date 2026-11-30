"""FBA and FVA analysis for Stage 4.0."""
from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse

from .models import FBAObjective, FBAObjectiveTerm, FBAResult, FVAInterval, FVAResult, SolverStatus
from .solver import build_fba_result, solve_lp


def run_fba(model_id: str, S: sparse.csr_matrix, reaction_ids: Sequence[str], bounds: Sequence[Tuple[Optional[float], Optional[float]]], objective: Optional[FBAObjective], *, tolerance: float = 1e-9, limitations: Optional[List[str]] = None, excluded_reactions=None, bound_provenance=None, provenance=None) -> FBAResult:
    status, x, obj, elapsed, solver = solve_lp(S, reaction_ids, bounds, objective, tolerance=tolerance)
    lims = list(limitations or [])
    if status != SolverStatus.OPTIMAL:
        if status in {SolverStatus.INFEASIBLE, SolverStatus.INFEASIBLE_OR_UNBOUNDED}:
            lims.append("No feasible flux distribution satisfies Sv=0 and bounds; model is infeasible or infeasible/unbounded")
        elif status == SolverStatus.UNBOUNDED:
            lims.append("Objective is unbounded under current constraints")
        elif status == SolverStatus.INSUFFICIENT_DATA:
            lims.append("Insufficient explicit data (bounds/objective/reactions) for FBA")
        return build_fba_result(model_id, status, objective, reaction_ids, bounds, None, None, elapsed, solver, n_constraints=S.shape[0], limitations=lims, excluded_reactions=excluded_reactions, bound_provenance=bound_provenance, provenance=provenance)
    return build_fba_result(model_id, status, objective, reaction_ids, bounds, x, obj, elapsed, solver, n_constraints=S.shape[0], limitations=lims, excluded_reactions=excluded_reactions, bound_provenance=bound_provenance, provenance=provenance)


def run_fva(model_id: str, S: sparse.csr_matrix, reaction_ids: Sequence[str], bounds: Sequence[Tuple[Optional[float], Optional[float]]], objective: Optional[FBAObjective], base_fba: FBAResult, *, fraction_of_optimum: float = 1.0, tolerance: float = 1e-9, max_reactions: int = 200) -> FVAResult:
    lims: List[str] = []
    if base_fba.status != SolverStatus.OPTIMAL or base_fba.objective_value is None:
        return FVAResult(model_id=model_id, status=SolverStatus.INSUFFICIENT_DATA, fraction_of_optimum=fraction_of_optimum, tolerance=tolerance, objective_value=base_fba.objective_value, intervals=[], limitations=["FVA requires an optimal base FBA solution"], solve_time_seconds=0.0)

    fraction = max(0.0, min(1.0, float(fraction_of_optimum)))
    # Add objective constraint: c^T v >= frac*opt for max, <= for min
    obj_sense = (objective.direction.lower() if objective else "maximize")
    opt = float(base_fba.objective_value)
    target = opt * fraction if obj_sense.startswith("max") else opt * (2 - fraction) if opt < 0 else opt / fraction if fraction > 0 else opt
    # More robust: for max, c^T v >= opt - (1-frac)*abs(opt); for min, c^T v <= opt + (1-frac)*abs(opt)
    delta = (1.0 - fraction) * abs(opt)
    if obj_sense.startswith("max"):
        obj_lb, obj_ub = opt - delta, None
    else:
        obj_lb, obj_ub = None, opt + delta

    # build objective row
    idx = {rid: i for i, rid in enumerate(reaction_ids)}
    row = np.zeros(len(reaction_ids), dtype=float)
    if objective and objective.terms:
        for term in objective.terms:
            if term.reaction_id in idx:
                row[idx[term.reaction_id]] += float(term.coefficient)

    A_ub = None
    b_ub = None
    if np.any(row != 0):
        if obj_sense.startswith("max"):
            # c^T v >= obj_lb => -c^T v <= -obj_lb
            A_ub = sparse.csr_matrix((-row).reshape(1, -1))
            b_ub = np.array([-obj_lb], dtype=float)
        else:
            # c^T v <= obj_ub
            A_ub = sparse.csr_matrix(row.reshape(1, -1))
            b_ub = np.array([obj_ub], dtype=float)

    n = len(reaction_ids)
    analyze_n = min(n, max(0, int(max_reactions)))
    if analyze_n < n:
        lims.append(f"FVA limited to first {analyze_n} reactions out of {n} for performance/scope")

    intervals: List[FVAInterval] = []
    total_time = 0.0
    for i in range(analyze_n):
        rid = reaction_ids[i]
        # min
        c_min = np.zeros(n)
        c_min[i] = 1.0
        t0 = __import__('time').perf_counter()
        res_min = __import__('scipy.optimize', fromlist=['linprog']).linprog(c_min, A_ub=A_ub, b_ub=b_ub, A_eq=S, b_eq=np.zeros(S.shape[0]), bounds=list(bounds), method='highs', options={'presolve': True})
        total_time += __import__('time').perf_counter() - t0
        # max as minimize -v_i
        c_max = np.zeros(n)
        c_max[i] = -1.0
        t0 = __import__('time').perf_counter()
        res_max = __import__('scipy.optimize', fromlist=['linprog']).linprog(c_max, A_ub=A_ub, b_ub=b_ub, A_eq=S, b_eq=np.zeros(S.shape[0]), bounds=list(bounds), method='highs', options={'presolve': True})
        total_time += __import__('time').perf_counter() - t0

        def st(res):
            if getattr(res, 'status', None) == 0: return SolverStatus.OPTIMAL
            if getattr(res, 'status', None) == 2: return SolverStatus.INFEASIBLE
            if getattr(res, 'status', None) == 3: return SolverStatus.UNBOUNDED
            return SolverStatus.ERROR
        smin, smax = st(res_min), st(res_max)
        vmin = float(res_min.fun) if smin == SolverStatus.OPTIMAL else None
        vmax = float(-res_max.fun) if smax == SolverStatus.OPTIMAL else None
        if vmin is not None and abs(vmin) < tolerance: vmin = 0.0
        if vmax is not None and abs(vmax) < tolerance: vmax = 0.0
        fixed = (vmin is not None and vmax is not None and abs(vmax - vmin) <= 1e-7)
        zero = (fixed and vmin is not None and abs(vmin) <= 1e-7)
        variable = (vmin is not None and vmax is not None and abs(vmax - vmin) > 1e-7)
        unbounded = (smin == SolverStatus.UNBOUNDED or smax == SolverStatus.UNBOUNDED)
        intervals.append(FVAInterval(reaction_id=rid, minimum=vmin, maximum=vmax, status_min=smin, status_max=smax, fixed=fixed, variable=variable, zero=zero, unbounded=unbounded))

    return FVAResult(model_id=model_id, status=SolverStatus.OPTIMAL, fraction_of_optimum=fraction, tolerance=tolerance, objective_value=opt, intervals=intervals, limitations=lims, solve_time_seconds=total_time)
