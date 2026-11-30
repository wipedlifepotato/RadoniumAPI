"""Stoichiometric matrix construction for Stage 4.0."""
from __future__ import annotations

from typing import Dict, List, Tuple

import numpy as np
from scipy import sparse

from .models import FBAMatrix, FBAModel, FBAValidationIssue


def build_stoichiometric_matrix(model: FBAModel) -> Tuple[sparse.csr_matrix, FBAMatrix, List[FBAValidationIssue]]:
    issues: List[FBAValidationIssue] = []
    active_reactions = [r for r in model.reactions if not r.excluded]
    metabolite_ids = [m.id for m in model.metabolites]
    metabolite_index = {mid: i for i, mid in enumerate(metabolite_ids)}
    reaction_ids = [r.id for r in active_reactions]

    rows: List[int] = []
    cols: List[int] = []
    data: List[float] = []

    for j, rxn in enumerate(active_reactions):
        if not rxn.metabolites:
            issues.append(FBAValidationIssue(severity="warning", code="EMPTY_REACTION", message="Reaction has no stoichiometric metabolites", reaction_id=rxn.id))
            continue
        # aggregate duplicate metabolite refs within reaction
        agg: Dict[str, float] = {}
        for met_id, coeff in rxn.metabolites.items():
            if met_id not in metabolite_index:
                issues.append(FBAValidationIssue(severity="error", code="UNKNOWN_METABOLITE", message=f"Reaction references unknown metabolite {met_id}", reaction_id=rxn.id, metabolite_id=met_id))
                continue
            try:
                value = float(coeff)
            except Exception:
                issues.append(FBAValidationIssue(severity="error", code="INVALID_COEFFICIENT", message="Coefficient is not numeric", reaction_id=rxn.id, metabolite_id=met_id))
                continue
            if not np.isfinite(value):
                issues.append(FBAValidationIssue(severity="error", code="NON_FINITE_COEFFICIENT", message="Coefficient is NaN/Infinity", reaction_id=rxn.id, metabolite_id=met_id))
                continue
            agg[met_id] = agg.get(met_id, 0.0) + value
        for met_id, value in agg.items():
            if abs(value) == 0.0:
                continue
            rows.append(metabolite_index[met_id])
            cols.append(j)
            data.append(float(value))

    shape = (len(metabolite_ids), len(reaction_ids))
    matrix = sparse.csr_matrix((data, (rows, cols)), shape=shape, dtype=float)

    rank = None
    try:
        if matrix.size and min(shape) > 0 and max(shape) <= 500:
            rank = int(np.linalg.matrix_rank(matrix.toarray()))
    except Exception:
        rank = None

    matrix_model = FBAMatrix(
        model_id=model.model_id,
        metabolite_ids=metabolite_ids,
        reaction_ids=reaction_ids,
        entries=[[float(r), float(c), float(v)] for r, c, v in zip(rows, cols, data)],
        shape=[shape[0], shape[1]],
        rank=rank,
        nnz=int(matrix.nnz),
        limitations=[],
    )
    return matrix, matrix_model, issues
