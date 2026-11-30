"""LP solver wrapper for Stage 4.0 using scipy.optimize.linprog (HiGHS)."""
from __future__ import annotations

import time
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from .models import FBAObjective, FBAResult, FBAFlux, SolverStatus


def _map_status(res) -> SolverStatus:
    # scipy/HiGHS statuses: 0 optimal, 1 iteration/time limit, 2 infeasible, 3 unbounded, 4 numerical difficulties
    status = getattr(res, "status", None)
    message = str(getattr(res, "message", "")).lower()
    if status == 0:
        return SolverStatus.OPTIMAL
    if status == 1:
        return SolverStatus.TIME_LIMIT
    if status == 2:
        return SolverStatus.INFEASIBLE
    if status == 3:
        return SolverStatus.UNBOUNDED
    if status == 4:
        if "infeasible" in message and "unbounded" in message:
            return SolverStatus.INFEASIBLE_OR_UNBOUNDED
        return SolverStatus.ERROR
    return SolverStatus.ERROR


def solve_lp(
    S: sparse.csr_matrix,
    reaction_ids: Sequence[str],
    bounds: Sequence[Tuple[Optional[float], Optional[float]]],
    objective: Optional[FBAObjective],
    *,
    tolerance: float = 1e-9,
    time_limit: Optional[float] = None,
) -> Tuple[SolverStatus, Optional[np.ndarray], Optional[float], float, str]:
    n = len(reaction_ids)
    if n == 0:
        return SolverStatus.INSUFFICIENT_DATA, None, None, 0.0, "scipy-highs"
    # build objective vector: linprog minimizes
    c = np.zeros(n, dtype=float)
    sense = (objective.direction.lower() if objective else "maximize")
    if objective and objective.terms:
        idx = {rid: i for i, rid in enumerate(reaction_ids)}
        for term in objective.terms:
            if term.reaction_id in idx:
                coeff = float(term.coefficient)
                c[idx[term.reaction_id]] += coeff
    # maximize -> minimize negative
    if sense.startswith("max"):
        c = -c

    b_eq = np.zeros(S.shape[0], dtype=float)
    bounds_list = []
    for lb, ub in bounds:
        if lb is None or ub is None:
            return SolverStatus.INSUFFICIENT_DATA, None, None, 0.0, "scipy-highs"
        bounds_list.append((float(lb), float(ub)))

    options = {"presolve": True}
    if time_limit is not None:
        options["time_limit"] = float(time_limit)

    start = time.perf_counter()
    try:
        res = linprog(
            c,
            A_eq=S,
            b_eq=b_eq,
            bounds=bounds_list,
            method="highs",
            options=options,
        )
    except Exception:
        return SolverStatus.ERROR, None, None, time.perf_counter() - start, "scipy-highs"
    elapsed = time.perf_counter() - start
    status = _map_status(res)
    if status != SolverStatus.OPTIMAL:
        return status, None, None, elapsed, "scipy-highs"

    x = np.array(res.x, dtype=float)
    obj = float(res.fun)
    if sense.startswith("max"):
        obj = -obj
    # numerical cleanup
    x[np.abs(x) < tolerance] = 0.0
    return status, x, obj, elapsed, "scipy-highs"


def build_fba_result(model_id: str, status: SolverStatus, objective: Optional[FBAObjective], reaction_ids: Sequence[str], bounds: Sequence[Tuple[Optional[float], Optional[float]]], fluxes: Optional[np.ndarray], objective_value: Optional[float], solve_time: float, solver: str, *, n_constraints: int = 0, limitations: Optional[List[str]] = None, excluded_reactions: Optional[List[Dict[str, object]]] = None, bound_provenance=None, provenance=None) -> FBAResult:
    flux_objs: List[FBAFlux] = []
    if fluxes is not None:
        for rid, (lb, ub), v in zip(reaction_ids, bounds, fluxes):
            lbv = float(lb) if lb is not None else None
            ubv = float(ub) if ub is not None else None
            val = float(v)
            flux_objs.append(FBAFlux(
                reaction_id=rid,
                flux=val,
                lower_bound=lbv,
                upper_bound=ubv,
                at_lower_bound=(lbv is not None and abs(val - lbv) <= 1e-7),
                at_upper_bound=(ubv is not None and abs(val - ubv) <= 1e-7),
            ))
    return FBAResult(
        model_id=model_id,
        status=status,
        objective_value=objective_value,
        objective=objective,
        fluxes=flux_objs,
        n_variables=len(reaction_ids),
        n_constraints=n_constraints,
        solve_time_seconds=solve_time,
        solver=solver,
        limitations=limitations or [],
        excluded_reactions=excluded_reactions or [],
        bound_provenance=bound_provenance or [],
        provenance=provenance or [],
    )
