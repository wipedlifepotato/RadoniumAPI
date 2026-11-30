"""Stage 4.0 FBA mathematical core tests (offline, synthetic)."""
from __future__ import annotations

import math

import pytest

from biochemistry.fba import FBAService, FBARequest, FBAObjective, FBAObjectiveTerm, SolverStatus


def svc():
    return FBAService()


def test_01_simple_chain_a_b_c():
    # A_ext -> A -> B -> C -> C_ext, objective maximize C_ext export
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1.0},"lower_bound":-10,"upper_bound":0,"direction":"LEFT_TO_RIGHT"},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10,"direction":"LEFT_TO_RIGHT"},
        {"id":"R2","metabolites":{"B":-1,"C":1},"lower_bound":0,"upper_bound":10,"direction":"LEFT_TO_RIGHT"},
        {"id":"EX_C","metabolites":{"C":-1},"lower_bound":0,"upper_bound":1000,"direction":"LEFT_TO_RIGHT"},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_C", coefficient=1.0)]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 10.0, abs_tol=1e-6)
    fluxes = {f.reaction_id: f.flux for f in res.fluxes}
    assert math.isclose(fluxes["EX_C"], 10.0, abs_tol=1e-6)


def test_02_branching_substrate():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-10,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"R2","metabolites":{"A":-1,"C":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
        {"id":"EX_C","metabolites":{"C":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B"), FBAObjectiveTerm(reaction_id="EX_C")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 10.0, abs_tol=1e-6)


def test_03_multiple_products():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-5,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1,"C":2},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
        {"id":"EX_C","metabolites":{"C":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_C")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 10.0, abs_tol=1e-6)


def test_04_reversible_reaction():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":-1000,"upper_bound":1000,"direction":"BIDIRECTIONAL","reversibility":"REVERSIBLE"},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 1.0, abs_tol=1e-6)


def test_05_irreversible_reaction_blocks_reverse():
    req = FBARequest(reactions=[
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":1000,"direction":"LEFT_TO_RIGHT","reversibility":"IRREVERSIBLE"},
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_A")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 0.0, abs_tol=1e-6)


def test_06_unknown_direction_not_auto_reversible():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"direction":"UNKNOWN","reversibility":"UNKNOWN"},  # no bounds
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.INSUFFICIENT_DATA
    assert any(e.get("reaction_id") == "R1" for e in res.excluded_reactions)


def test_07_elementally_unbalanced_but_mathematically_allowed_matrix():
    # Matrix is built from provided stoichiometry; element balance is separate concern.
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"Rbad","metabolites":{"A":-1,"B":2},"lower_bound":0,"upper_bound":10},  # mathematically fine
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 2.0, abs_tol=1e-6)


def test_08_unknown_coefficient_excluded_not_silent():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"R1","metabolites":{"A":float('nan'),"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.INSUFFICIENT_DATA
    assert any(e.get("reaction_id") == "R1" for e in res.excluded_reactions)


def test_09_incompatible_bounds():
    req = FBARequest(reactions=[
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":5,"upper_bound":1},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="R1")]))
    validation = svc().validate(req)
    assert not validation.can_run_fba
    assert any(i.code == "INVALID_BOUNDS" for i in validation.issues)


def test_10_infeasible_model():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":0,"upper_bound":0},  # no A
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":1,"upper_bound":10},  # requires A
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status in {SolverStatus.INFEASIBLE, SolverStatus.INFEASIBLE_OR_UNBOUNDED}


def test_11_unbounded_objective():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":1},"lower_bound":-1000,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_A")]))
    res = svc().run(req)
    assert res.status in {SolverStatus.UNBOUNDED, SolverStatus.INFEASIBLE_OR_UNBOUNDED, SolverStatus.OPTIMAL}


def test_12_missing_objective_reaction():
    req = FBARequest(reactions=[
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="MISSING")]))
    validation = svc().validate(req)
    assert not validation.can_run_fba
    assert any(i.code == "OBJECTIVE_REACTION_MISSING" for i in validation.issues)


def test_13_zero_flux():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":0,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":10},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 0.0, abs_tol=1e-6)


def test_14_multiple_optimal_solutions():
    # two parallel pathways with same objective contribution
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-10,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"R2","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 10.0, abs_tol=1e-6)


def test_15_fva_fixed_flux():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-5,"upper_bound":-5},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    fva = svc().fva(req)
    assert fva.status == SolverStatus.OPTIMAL
    by_id = {i.reaction_id: i for i in fva.intervals}
    assert by_id["R1"].fixed
    assert math.isclose(by_id["R1"].minimum or 0, 5.0, abs_tol=1e-6)


def test_16_fva_variable_flux():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-10,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"R2","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]), fraction_of_optimum=1.0)
    fva = svc().fva(req)
    by_id = {i.reaction_id: i for i in fva.intervals}
    assert by_id["R1"].variable
    assert math.isclose(by_id["R1"].minimum or 0, 0.0, abs_tol=1e-6)
    assert math.isclose(by_id["R1"].maximum or 0, 10.0, abs_tol=1e-6)


def test_17_incomplete_organism_network_missing_bounds():
    # organism-like incomplete reactions: no bounds -> insufficient data
    req = FBARequest(reactions=[
        {"id":"R1","metabolites":{"A":-1,"B":1},"direction":"UNKNOWN"},  # missing bounds
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="R1")]))
    res = svc().run(req)
    assert res.status == SolverStatus.INSUFFICIENT_DATA


def test_18_user_defined_bounds_with_provenance():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"direction":"UNKNOWN"},
        {"id":"R1","metabolites":{"A":-1,"B":1},"direction":"UNKNOWN"},
        {"id":"EX_B","metabolites":{"B":-1},"direction":"UNKNOWN"},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]), bounds={
        "EX_A": {"lower_bound": -3, "upper_bound": 0, "source":"USER_DEFINED", "reason":"diagnostic"},
        "R1": {"lower_bound": 0, "upper_bound": 10, "source":"USER_DEFINED", "reason":"diagnostic"},
        "EX_B": {"lower_bound": 0, "upper_bound": 1000, "source":"USER_DEFINED", "reason":"diagnostic"},
    }, diagnostic_bounds=True)
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 3.0, abs_tol=1e-6)
    assert any(bp.reaction_id == "R1" and bp.source.value == "USER_DEFINED" for bp in res.bound_provenance)


def test_19_multiple_compartments_distinct_metabolites():
    req = FBARequest(reactions=[
        {"id":"EX_Ac","metabolites":{"A_c":-1},"lower_bound":-1,"upper_bound":0},
        {"id":"TR","metabolites":{"A_c":-1,"A_m":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_Am","metabolites":{"A_m":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_Am")]))
    res = svc().run(req)
    assert res.status == SolverStatus.OPTIMAL
    assert math.isclose(res.objective_value or 0, 1.0, abs_tol=1e-6)


def test_20_reproducibility():
    req = FBARequest(reactions=[
        {"id":"EX_A","metabolites":{"A":-1},"lower_bound":-10,"upper_bound":0},
        {"id":"R1","metabolites":{"A":-1,"B":1},"lower_bound":0,"upper_bound":10},
        {"id":"EX_B","metabolites":{"B":-1},"lower_bound":0,"upper_bound":1000},
    ], objective=FBAObjective(direction="maximize", terms=[FBAObjectiveTerm(reaction_id="EX_B")]))
    a = svc().run(req)
    b = svc().run(req)
    assert a.status == b.status == SolverStatus.OPTIMAL
    assert math.isclose((a.objective_value or 0), (b.objective_value or 0), abs_tol=1e-12)
    assert [f.flux for f in a.fluxes] == pytest.approx([f.flux for f in b.fluxes], abs=1e-12)
