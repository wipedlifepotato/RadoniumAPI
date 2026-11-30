"""Stage 3.2: local network analysis, fully offline."""
from __future__ import annotations

from datetime import datetime, timezone

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from biochemistry import router as router_module
from biochemistry.databases import base as adapter_base
from biochemistry.models import (
    BiochemicalReaction,
    EquationDirection,
    PathwayRecord,
    PhysiologicalDirection,
    Provenance,
    SourceName,
)
from biochemistry.network import (
    BalanceStatus,
    DirectionMode,
    analyze_gaps,
    build_network,
    connected_components,
    components_report,
    cycles_report,
    dead_ends_report,
    find_alternative_routes,
    find_cycles,
    find_dead_ends,
    find_routes,
    find_shortest_routes,
    network_stats,
)
from biochemistry.pathways import find_pathways
from biochemistry.reactions import equation_direction
from biochemistry.router import router, set_adapters
from biochemistry.structures import identify


def _reaction(
    identifier: str,
    equation: str,
    direction: EquationDirection | None = None,
    *,
    ec_numbers: list[str] | None = None,
    comparisons: list[dict] | None = None,
) -> BiochemicalReaction:
    """Explicitly artificial reaction used only for algorithm tests."""

    return BiochemicalReaction(
        id=identifier,
        source=SourceName.KEGG,
        name=identifier,
        equation=equation,
        equation_direction=direction or equation_direction(equation),
        physiological_direction=PhysiologicalDirection.UNKNOWN,
        ec_numbers=ec_numbers or [],
        comparisons=comparisons or [],
        limitations=["artificial graph; not a biochemical claim"],
        provenance=[
            Provenance(
                source=SourceName.KEGG,
                record_id=identifier,
                url=f"https://example.invalid/{identifier}",
                field="EQUATION",
                claim=equation,
                method="artificial test graph",
                retrieved_at=datetime.now(timezone.utc),
                limitations=["artificial graph; not a biochemical claim"],
            )
        ],
    )


def _pathway(*reactions: BiochemicalReaction, identifier: str = "mapX") -> PathwayRecord:
    return PathwayRecord(
        id=identifier,
        name="artificial test pathway",
        source=SourceName.KEGG,
        reactions=list(reactions),
    )


def _network(
    *reactions: BiochemicalReaction,
    mode: DirectionMode = DirectionMode.REVERSIBLE,
) -> object:
    return build_network(
        [_pathway(*reactions)], mode=mode, verify_balance=False
    )


def test_direct_route_uses_exact_coefficients():
    network = _network(_reaction("R1", "2 A => B"))
    result = find_shortest_routes(network, "A", "B")
    route = result.routes[0]
    assert route.metabolites == ["A", "B"]
    assert route.reactions == ["R1"]
    assert route.coefficient_delta == {"A": "-2", "B": "1"}
    assert route.steps[0].coefficient_source == "2"
    assert route.quality.confirmed_direction_count == 1


def test_multiple_alternative_routes_and_baseline_exclusion():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "A => C"),
    )
    routes = find_routes(network, "A", "C", max_length=3, max_routes=10).routes
    assert {tuple(item.reactions) for item in routes} == {
        ("R3",),
        ("R1", "R2"),
    }
    assert [item.reactions for item in find_shortest_routes(network, "A", "C").routes] == [
        ["R3"]
    ]
    alternatives = find_alternative_routes(network, "A", "C", max_length=3)
    assert [item.reactions for item in alternatives.routes[1:]] == [["R1", "R2"]]
    assert alternatives.parameters["method"] == "bounded k-shortest loopless"
    assert alternatives.routes[0].shared_reaction_segments == [["R3"]]


def test_absent_route_is_not_evidence_of_absence():
    network = _network(_reaction("R1", "A => B"), _reaction("R2", "C => D"))
    result = find_routes(network, "A", "D")
    assert result.routes == []
    assert any("not proof" in item for item in result.limitations)


def test_reversible_reaction_traverses_both_ways_only_in_reversible_mode():
    reaction = _reaction("R1", "A <=> B")
    strict = build_network(
        [_pathway(reaction)], mode=DirectionMode.STRICT, verify_balance=False
    )
    reversible = build_network(
        [_pathway(reaction)], mode=DirectionMode.REVERSIBLE, verify_balance=False
    )
    assert find_routes(strict, "A", "B").routes == []
    assert find_routes(strict, "B", "A").routes == []
    for source, target in (("A", "B"), ("B", "A")):
        step = find_routes(reversible, source, target).routes[0].steps[0]
        assert step.reversible is True
        assert step.direction_status == "reversible"


def test_reverse_arrow_keeps_its_written_direction():
    network = _network(_reaction("R1", "A <= B"))
    assert find_routes(network, "B", "A").routes[0].steps[0].direction_status == (
        "explicit_reverse"
    )
    assert find_routes(network, "A", "B").routes == []


def test_unknown_direction_is_not_confirmed_and_stays_in_own_mode():
    reaction = _reaction("R1", "A => B", EquationDirection.UNKNOWN)
    strict = build_network(
        [_pathway(reaction)], mode=DirectionMode.STRICT, verify_balance=False
    )
    exploratory = build_network(
        [_pathway(reaction)],
        mode=DirectionMode.UNKNOWN_DIRECTION,
        verify_balance=False,
    )
    assert find_routes(strict, "A", "B").routes == []
    route = find_routes(exploratory, "A", "B").routes[0]
    assert route.steps[0].unknown_direction is True
    assert route.quality.unknown_direction_count == 1
    assert route.quality.confirmed_direction_count == 0
    assert any("not a confirmed transition" in item for item in route.limitations)


def test_cycle_detection_returns_reactions_and_metabolites():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => A"),
    )
    cycles, truncated = find_cycles(network, max_length=3)
    assert truncated is False
    assert len(cycles) == 1
    assert set(cycles[0].metabolites) == {"A", "B", "C"}
    assert set(cycles[0].reactions) == {"R1", "R2", "R3"}
    assert any("not proof" in item for item in cycles[0].limitations)


def test_multiple_connected_components_are_separate():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "C => D"),
    )
    components = connected_components(network)
    assert len(components) == 2
    assert {tuple(item.metabolites) for item in components} == {
        ("A", "B"),
        ("C", "D"),
    }


def test_dead_ends_are_directional_and_explain_open_boundaries():
    network = _network(_reaction("R1", "A => B"), _reaction("R2", "C => D"))
    report = find_dead_ends(network)
    assert report.consumed_not_produced == ["A", "C"]
    assert report.produced_not_consumed == ["B", "D"]
    assert any("not prove" in item for item in report.limitations)


def test_currency_metabolites_are_optional_and_reported():
    network = _network(
        _reaction("R1", "A => C00002"),
        _reaction("R2", "C00002 => B"),
        _reaction("R3", "A => B"),
    )
    with_currency = {
        tuple(item.reactions)
        for item in find_routes(network, "A", "B").routes
    }
    without_currency = {
        tuple(item.reactions)
        for item in find_routes(
            network, "A", "B", exclude_currency=True
        ).routes
    }
    assert ("R1", "R2") in with_currency
    assert ("R1", "R2") not in without_currency
    assert ("R3",) in without_currency
    report = dead_ends_report(network)
    assert set(report) == {
        "with_currency",
        "without_currency",
        "excluded_currency_metabolites",
    }
    assert "C00002" in report["excluded_currency_metabolites"]


def test_duplicate_parallel_edges_do_not_duplicate_routes():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
    )
    edge_data = dict(network.projection.get_edge_data("A", "B")[0])
    network.projection.add_edge("A", "B", **edge_data)
    routes = find_routes(network, "A", "C").routes
    assert [tuple(item.reactions) for item in routes] == [("R1", "R2")]


def test_max_length_and_max_routes_are_hard_limits():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => D"),
    )
    assert find_routes(network, "A", "D", max_length=1).routes == []
    assert [item.reactions for item in find_routes(network, "A", "D", max_length=3).routes] == [
        ["R1", "R2", "R3"]
    ]
    capped = find_routes(network, "A", "D", max_routes=1, max_length=3)
    assert len(capped.routes) == 1
    assert capped.parameters["max_routes"] == 1


def test_incomplete_equation_is_not_a_usable_transition():
    network = _network(_reaction("R1", "n A => B"))
    assert find_routes(network, "A", "B").routes == []
    gaps = analyze_gaps(network)
    assert "R1" in gaps.incomplete_equations
    assert any("R1" in item for item in gaps.unknown_participants)


def test_unbalanced_reaction_is_reported_but_not_silently_removed():
    network = _network(_reaction("R1", "A => B"))
    network.balance["R1"] = {
        "status": BalanceStatus.UNBALANCED.value,
        "element_status": BalanceStatus.UNBALANCED.value,
        "charge_status": BalanceStatus.BALANCED.value,
        "limitations": [],
    }
    route = find_routes(network, "A", "B").routes[0]
    assert route.steps[0].balance_status == "UNBALANCED"
    assert route.quality.unbalanced_count == 1
    assert "R1" in analyze_gaps(network).unbalanced_reactions


def test_insufficient_balance_data_is_visible_without_excluding_reaction():
    network = _network(_reaction("R1", "A => B"))
    network.balance["R1"] = {
        "status": BalanceStatus.INSUFFICIENT_DATA.value,
        "element_status": BalanceStatus.BALANCED.value,
        "charge_status": BalanceStatus.INSUFFICIENT_DATA.value,
        "limitations": ["no curated charge"],
    }
    route = find_routes(network, "A", "B").routes[0]
    assert route.quality.insufficient_data_count == 1
    assert any("not excluded automatically" in item for item in route.limitations)
    assert "R1" in analyze_gaps(network).insufficient_balance


def test_kegg_rhea_comparison_statuses_are_preserved():
    reaction = _reaction(
        "R1",
        "A => B",
        comparisons=[
            {"rhea_id": "RHEA:1", "status": "MATCH"},
            {"rhea_id": "RHEA:2", "status": "PARTIAL_MATCH"},
            {"rhea_id": "RHEA:3", "status": "CONFLICT"},
            {"rhea_id": "RHEA:4", "status": "INSUFFICIENT_DATA"},
        ],
    )
    route = find_routes(_network(reaction), "A", "B").routes[0]
    assert route.steps[0].comparison_statuses == [
        "MATCH",
        "PARTIAL_MATCH",
        "CONFLICT",
        "INSUFFICIENT_DATA",
    ]
    assert route.steps[0].kegg_rhea_conflicts == ["RHEA:3"]
    assert route.quality.comparison_status_counts == {
        "CONFLICT": 1,
        "INSUFFICIENT_DATA": 1,
        "MATCH": 1,
        "PARTIAL_MATCH": 1,
    }


def test_provenance_and_node_attributes_survive_graph_build():
    reaction = _reaction("R1", "A => B", ec_numbers=["1.1.1.1"])
    network = _network(reaction)
    attributes = network.graph.nodes["r:R1"]
    assert attributes["kind"] == "reaction"
    assert attributes["source"] == "KEGG"
    assert attributes["provenance"]
    assert attributes["limitations"]
    assert network.graph.nodes["m:A"]["kind"] == "metabolite"
    route = find_routes(network, "A", "B").routes[0]
    assert route.provenance
    assert route.steps[0].ec_numbers == ["1.1.1.1"]


def test_expansion_guard_truncates_instead_of_exploding():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => D"),
    )
    result = find_routes(network, "A", "D", max_expansions=1)
    assert result.truncated is True
    assert any("not a full route census" in item for item in result.limitations)


def test_statistics_include_required_counts():
    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => C"),
        _reaction("R3", "C => A"),
        _reaction("R4", "D => E", EquationDirection.UNKNOWN),
    )
    stats = network_stats(network)
    assert stats.reactions == 4
    assert stats.metabolites == 5
    assert stats.edges == 8
    assert stats.projection_edges == 3
    assert stats.components == 2
    assert stats.cycles == 1
    assert stats.unknown_direction_reactions == 1
    assert stats.currency_metabolites


def test_real_fixtures_support_alternative_routes(biochem_offline_sources):
    adapters = biochem_offline_sources
    compound = identify("glucose", adapters)
    records, limitations = find_pathways(compound, adapters)
    assert records
    network = build_network(records, adapters=adapters, verify_balance=True)
    result = find_routes(network, "C00267", "C00668", max_length=2, max_routes=10)
    assert result.routes
    assert set(result.routes[0].metabolites) == {"C00267", "C00668"}
    assert {tuple(item.reactions) for item in result.routes} >= {
        ("R01786",),
        ("R02189",),
        ("R09085",),
    }
    assert any(item.provenance for item in result.routes)
    assert limitations


@pytest.fixture()
def api_client(biochem_offline_sources):
    app = FastAPI()
    for route in router.routes:
        app.routes.append(route)
    router_module._analyses.clear()
    router_module._network_cache.clear()
    router_module._source_cache.clear()
    adapter_base._failures.clear()
    set_adapters(biochem_offline_sources)
    with TestClient(app) as client:
        yield client
    set_adapters(None)


def test_network_api_returns_results_provenance_parameters_and_timing(api_client):
    response = api_client.get(
        "/api/biochemistry/network/routes",
        params={
            "q": "glucose",
            "source": "C00267",
            "target": "C00668",
            "max_length": 2,
            "max_routes": 5,
        },
    )
    assert response.status_code == 200
    payload = response.json()
    assert payload["result"]["routes"]
    assert payload["node_ids"]
    assert payload["provenance"]
    assert payload["parameters"]["direction_mode"] == "reversible"
    assert payload["elapsed_ms"] >= 0
    assert 'data-kind="reaction"' in payload["svg"]
    assert payload["analysis_id"]


def test_network_api_reuses_cached_source_on_repeated_query(
    api_client, monkeypatch
):
    calls = {"count": 0}
    original = router_module.identify

    def counted(query, adapters):
        calls["count"] += 1
        return original(query, adapters)

    monkeypatch.setattr(router_module, "identify", counted)
    for _ in range(2):
        response = api_client.get(
            "/api/biochemistry/network/routes",
            params={
                "q": "glucose",
                "source": "C00267",
                "target": "C00668",
                "max_length": 2,
            },
        )
        assert response.status_code == 200
    assert calls["count"] == 1


def test_network_api_components_cycles_dead_ends_and_stats(api_client):
    for path in (
        "/api/biochemistry/network/components",
        "/api/biochemistry/network/cycles",
        "/api/biochemistry/network/dead-ends",
        "/api/biochemistry/network/stats",
    ):
        response = api_client.get(path, params={"q": "glucose"})
        assert response.status_code == 200, path
        payload = response.json()
        assert "with_currency" in payload["result"] or path.endswith("stats")
        assert payload["node_ids"]
        assert payload["provenance"]
        assert payload["limitations"]
        assert payload["elapsed_ms"] >= 0
    stats = api_client.get(
        "/api/biochemistry/network/stats", params={"q": "glucose"}
    ).json()["result"]
    assert stats["reactions"] > 0
    assert stats["balance_status_counts"]
    assert stats["gaps"]


def test_network_api_can_reuse_pathways_snapshot(api_client):
    pathways = api_client.get(
        "/api/biochemistry/pathways", params={"q": "glucose"}
    ).json()
    analysis_id = pathways["analysis_id"]
    response = api_client.get(
        "/api/biochemistry/network/stats",
        params={"q": "glucose", "analysis_id": analysis_id},
    )
    assert response.status_code == 200
    assert response.json()["analysis_id"] == analysis_id


def test_network_api_validates_parameters(api_client):
    assert api_client.get("/api/biochemistry/network/stats").status_code == 422
    responses = [
        api_client.get(
            "/api/biochemistry/network/routes",
            params={
                "q": "glucose",
                "source": "C00267",
                "target": "C00668",
                "direction_mode": "made_up",
            },
        ),
        api_client.get(
            "/api/biochemistry/network/routes",
            params={
                "q": "glucose",
                "source": "C00267",
                "target": "C00668",
                "max_length": 0,
            },
        ),
    ]
    assert all(item.status_code == 422 for item in responses)


def test_network_svg_marks_cycles_dead_ends_and_unknown_direction():
    from biochemistry.visualization import render_network_svg
    from biochemistry.network import network_visualization_data

    network = _network(
        _reaction("R1", "A => B"),
        _reaction("R2", "B => A"),
        _reaction("R3", "C => D", EquationDirection.UNKNOWN),
    )
    svg = render_network_svg(
        network_visualization_data(
            network,
            cycle_metabolites=["A"],
            cycle_reactions=["R1"],
            dead_end_metabolites=["D"],
        )
    )
    assert 'data-kind="metabolite"' in svg
    assert 'data-kind="reaction"' in svg
    assert "biochem-cycle" in svg
    assert "biochem-dead-end" in svg
    assert 'data-unknown="true"' in svg
    assert 'data-reaction="R3"' in svg
