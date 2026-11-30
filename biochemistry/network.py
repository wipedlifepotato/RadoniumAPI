"""Local metabolic network analysis over curated reactions.

This module does not predict biochemistry.  It builds a bipartite graph from
already curated KEGG/Rhea/ChEBI/UniProt-derived reactions and performs bounded,
explainable graph analysis.  Reachable does not mean physiologically feasible,
and missing does not mean absent in nature.
"""
from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass, field
from enum import Enum
from fractions import Fraction
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import networkx as nx
from pydantic import BaseModel, Field

from .balance import BalanceStatus, balance_reaction
from .models import BiochemicalReaction, CompoundRole, EquationDirection, Provenance
from .pathways import PathwayRecord
from .reactions import EquationParseResult, parse_equation_detailed

DEFAULT_CURRENCY_METABOLITES = frozenset(
    {
        "C00001",  # H2O
        "C00002",  # ATP
        "C00008",  # ADP
        "C00009",  # phosphate
        "C00013",  # diphosphate
        "C00020",  # AMP
        "C00024",  # CoA
        "C00080",  # H+
        "C00003",  # NAD+
        "C00004",  # NADH
        "C00005",  # NADP+
        "C00006",  # NADPH
    }
)

_MAX_EXPANSIONS = 20000
_MAX_CYCLES = 100
_MAX_CYCLE_LENGTH = 10
_MAX_GAP_PAIRS = 100


class DirectionMode(str, Enum):
    """Which curated arrows may be traversed.

    STRICT: only explicitly written LEFT_TO_RIGHT / RIGHT_TO_LEFT reactions.
    REVERSIBLE: explicit arrows plus BIDIRECTIONAL reactions, both ways.
    UNKNOWN_DIRECTION: also explore UNKNOWN arrows, but every such step is
    marked and stays in a separate mode; it is never a confirmed transition.
    """

    STRICT = "strict"
    REVERSIBLE = "reversible"
    UNKNOWN_DIRECTION = "unknown_direction"


class NetworkNodeKind(str, Enum):
    METABOLITE = "metabolite"
    REACTION = "reaction"


class NetworkNode(BaseModel):
    id: str
    kind: NetworkNodeKind
    source: str
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    attributes: Dict[str, Any] = Field(default_factory=dict)


class RouteStep(BaseModel):
    source_metabolite: str
    reaction_id: str
    target_metabolite: str
    coefficient_source: Optional[str] = None
    coefficient_target: Optional[str] = None
    direction_status: str
    reversible: bool = False
    unknown_direction: bool = False
    balance_status: str = BalanceStatus.INSUFFICIENT_DATA.value
    comparison_statuses: List[str] = Field(default_factory=list)
    kegg_rhea_conflicts: List[str] = Field(default_factory=list)
    ec_numbers: List[str] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class RouteQuality(BaseModel):
    reaction_count: int
    intermediate_metabolite_count: int
    confirmed_direction_count: int
    reversible_count: int
    unknown_direction_count: int
    unbalanced_count: int
    insufficient_data_count: int
    kegg_rhea_conflict_count: int
    comparison_status_counts: Dict[str, int] = Field(default_factory=dict)
    ec_annotated_reaction_count: int
    notes: List[str] = Field(default_factory=list)


class Route(BaseModel):
    source: str
    target: str
    metabolites: List[str]
    reactions: List[str]
    steps: List[RouteStep]
    quality: RouteQuality
    # Source/target coefficients only.  This is not Stage 3.1 element balancing.
    coefficient_delta: Dict[str, str] = Field(default_factory=dict)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    # Stage 3.3 additive: segments relative to baseline alternative-route search.
    shared_reaction_segments: List[List[str]] = Field(default_factory=list)
    unique_reaction_segments: List[List[str]] = Field(default_factory=list)


class RouteSearchResult(BaseModel):
    routes: List[Route] = Field(default_factory=list)
    node_ids: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)
    parameters: Dict[str, Any] = Field(default_factory=dict)
    truncated: bool = False
    baseline_reactions: List[str] = Field(default_factory=list)


class NetworkComponent(BaseModel):
    node_ids: List[str] = Field(default_factory=list)
    metabolites: List[str] = Field(default_factory=list)
    reactions: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class NetworkCycle(BaseModel):
    metabolites: List[str] = Field(default_factory=list)
    reactions: List[str] = Field(default_factory=list)
    direction_statuses: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class DeadEnds(BaseModel):
    produced_not_consumed: List[str] = Field(default_factory=list)
    consumed_not_produced: List[str] = Field(default_factory=list)
    no_usable_reactions: List[str] = Field(default_factory=list)
    blocked_by_unknown_direction: List[str] = Field(default_factory=list)
    provenance: List[Provenance] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class GapReport(BaseModel):
    missing_links: List[List[str]] = Field(default_factory=list)
    unknown_participants: List[str] = Field(default_factory=list)
    missing_ec: List[str] = Field(default_factory=list)
    unconfirmed_direction: List[str] = Field(default_factory=list)
    incomplete_equations: List[str] = Field(default_factory=list)
    insufficient_balance: List[str] = Field(default_factory=list)
    unbalanced_reactions: List[str] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


class NetworkStats(BaseModel):
    reactions: int
    metabolites: int
    edges: int
    projection_edges: int
    components: int
    cycles: int
    dead_end_metabolites: int
    unknown_direction_reactions: int
    usable_reactions: int
    incomplete_equations: int
    balance_status_counts: Dict[str, int] = Field(default_factory=dict)
    currency_metabolites: List[str] = Field(default_factory=list)
    limitations: List[str] = Field(default_factory=list)


@dataclass
class MetabolicNetwork:
    graph: nx.DiGraph
    projection: nx.MultiDiGraph
    mode: DirectionMode
    reactions: Dict[str, BiochemicalReaction] = field(default_factory=dict)
    parsed: Dict[str, EquationParseResult] = field(default_factory=dict)
    balance: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    currency_metabolites: Set[str] = field(default_factory=set)
    limitations: List[str] = field(default_factory=list)
    parameters: Dict[str, Any] = field(default_factory=dict)
    created_at: str = ""


def _dedupe_provenance(items: Iterable[Any]) -> List[Provenance]:
    result: List[Provenance] = []
    for item in items:
        provenance = (
            item if isinstance(item, Provenance) else Provenance.model_validate(item)
        )
        if provenance not in result:
            result.append(provenance)
    return result


def _node_provenance(graph: nx.DiGraph, node_ids: Iterable[str]) -> List[Provenance]:
    items: List[Any] = []
    for node_id in node_ids:
        if node_id in graph:
            items.extend(graph.nodes[node_id].get("provenance", []))
    return _dedupe_provenance(items)


def _node_limitations(graph: nx.DiGraph, node_ids: Iterable[str]) -> List[str]:
    result: List[str] = []
    for node_id in node_ids:
        if node_id in graph:
            for item in graph.nodes[node_id].get("limitations", []):
                if item not in result:
                    result.append(item)
    return result


def _direction_status(direction: EquationDirection) -> str:
    if direction is EquationDirection.LEFT_TO_RIGHT:
        return "explicit_forward"
    if direction is EquationDirection.RIGHT_TO_LEFT:
        return "explicit_reverse"
    if direction is EquationDirection.BIDIRECTIONAL:
        return "reversible"
    return "unknown"


def _traversal_pairs(
    direction: EquationDirection,
    substrates: Sequence[str],
    products: Sequence[str],
    mode: DirectionMode,
) -> Tuple[List[Tuple[str, str]], str]:
    """Return metabolte pairs and status; UNKNOWN never becomes reversible."""

    status = _direction_status(direction)
    if direction is EquationDirection.LEFT_TO_RIGHT:
        return [(a, b) for a in substrates for b in products], status
    if direction is EquationDirection.RIGHT_TO_LEFT:
        return [(b, a) for b in products for a in substrates], status
    if direction is EquationDirection.BIDIRECTIONAL:
        if mode is DirectionMode.STRICT:
            return [], "reversible_excluded_by_mode"
        return (
            [(a, b) for a in substrates for b in products]
            + [(b, a) for b in products for a in substrates]
        ), status
    if mode is DirectionMode.UNKNOWN_DIRECTION:
        return (
            [(a, b) for a in substrates for b in products]
            + [(b, a) for b in products for a in substrates]
        ), "unknown_direction_exploratory"
    return [], "unknown_excluded_by_mode"


def build_network(
    pathways: Sequence[PathwayRecord],
    adapters: Optional[Dict[str, Any]] = None,
    mode: DirectionMode = DirectionMode.REVERSIBLE,
    verify_balance: bool = True,
    currency_metabolites: Optional[Iterable[str]] = None,
    max_reactions: int = 80,
) -> MetabolicNetwork:
    """Build a bipartite graph from curated reactions; no network I/O in traversal."""

    graph = nx.DiGraph()
    projection = nx.MultiDiGraph()
    reactions: Dict[str, BiochemicalReaction] = {}
    parsed: Dict[str, EquationParseResult] = {}
    balance: Dict[str, Dict[str, Any]] = {}
    limitations: List[str] = []
    currency = set(
        currency_metabolites
        if currency_metabolites is not None
        else DEFAULT_CURRENCY_METABOLITES
    )

    for pathway in pathways:
        for reaction in pathway.reactions:
            if reaction.id in reactions:
                continue
            if len(reactions) >= max_reactions:
                limitations.append(
                    f"network truncated at {max_reactions} reactions; "
                    "results are not a whole-network census"
                )
                break
            reactions[reaction.id] = reaction
            result = parse_equation_detailed(reaction.equation)
            parsed[reaction.id] = result
            usable = (
                result.usable_for_stoichiometry
                and not result.unknown_coefficients
                and bool(result.substrates)
                and bool(result.products)
            )
            direction = reaction.equation_direction
            reaction_node = f"r:{reaction.id}"
            graph.add_node(
                reaction_node,
                kind=NetworkNodeKind.REACTION.value,
                id=reaction.id,
                source=reaction.source.value,
                provenance=[item.model_dump(mode="json") for item in reaction.provenance],
                limitations=list(reaction.limitations),
                equation=reaction.equation,
                equation_complete=result.complete,
                usable=usable,
                equation_direction=direction.value,
                physiological_direction=reaction.physiological_direction.value,
                ec_numbers=list(reaction.ec_numbers),
                comparisons=[dict(item) for item in reaction.comparisons],
            )

            compound_ids = [item.compound_id for item in result.substrates + result.products]
            for compound_id in compound_ids:
                metabolite_node = f"m:{compound_id}"
                if metabolite_node not in graph:
                    graph.add_node(
                        metabolite_node,
                        kind=NetworkNodeKind.METABOLITE.value,
                        id=compound_id,
                        source=reaction.source.value,
                        provenance=[
                            item.model_dump(mode="json") for item in reaction.provenance
                        ],
                        limitations=[],
                    )
                if compound_id not in projection:
                    projection.add_node(
                        compound_id,
                        kind=NetworkNodeKind.METABOLITE.value,
                        id=compound_id,
                        source=reaction.source.value,
                    )

            for item, role in (
                *((item, "substrate") for item in result.substrates),
                *((item, "product") for item in result.products),
            ):
                metabolite_node = f"m:{item.compound_id}"
                coefficient = item.coefficient
                if role == "product":
                    graph.add_edge(
                        reaction_node,
                        metabolite_node,
                        role=role,
                        coefficient=coefficient,
                        data_source=reaction.source.value,
                    )
                else:
                    graph.add_edge(
                        metabolite_node,
                        reaction_node,
                        role=role,
                        coefficient=coefficient,
                        data_source=reaction.source.value,
                    )

            if not usable:
                continue
            pairs, status = _traversal_pairs(
                direction,
                [item.compound_id for item in result.substrates],
                [item.compound_id for item in result.products],
                mode,
            )
            for source_id, target_id in pairs:
                projection.add_edge(
                    source_id,
                    target_id,
                    reaction_id=reaction.id,
                    direction_status=status,
                    reversible=direction is EquationDirection.BIDIRECTIONAL,
                    unknown_direction=direction is EquationDirection.UNKNOWN,
                    coefficient_source=_coefficient_for(
                        result, source_id, CompoundRole.SUBSTRATE
                    )
                    if direction is not EquationDirection.RIGHT_TO_LEFT
                    else _coefficient_for(result, source_id, CompoundRole.PRODUCT),
                    coefficient_target=_coefficient_for(
                        result, target_id, CompoundRole.PRODUCT
                    )
                    if direction is not EquationDirection.RIGHT_TO_LEFT
                    else _coefficient_for(result, target_id, CompoundRole.SUBSTRATE),
                    data_source=reaction.source.value,
                )

            if verify_balance and adapters is not None:
                try:
                    report = balance_reaction(reaction.id, adapters)
                    balance[reaction.id] = {
                        "status": report.status.value,
                        "element_status": report.element_status.value,
                        "charge_status": report.charge_status.value,
                        "equation_complete": report.equation_complete,
                        "usable_for_stoichiometry": report.usable_for_stoichiometry,
                        "limitations": list(report.limitations),
                    }
                except Exception as exc:
                    balance[reaction.id] = {
                        "status": BalanceStatus.INSUFFICIENT_DATA.value,
                        "element_status": BalanceStatus.INSUFFICIENT_DATA.value,
                        "charge_status": BalanceStatus.INSUFFICIENT_DATA.value,
                        "equation_complete": result.complete,
                        "usable_for_stoichiometry": False,
                        "limitations": [f"balance verification failed: {exc}"],
                    }
        if len(reactions) >= max_reactions:
            break

    from datetime import datetime, timezone

    return MetabolicNetwork(
        graph=graph,
        projection=projection,
        mode=mode,
        reactions=reactions,
        parsed=parsed,
        balance=balance,
        currency_metabolites=currency,
        limitations=limitations,
        parameters={
            "mode": mode.value,
            "verify_balance": verify_balance,
            "max_reactions": max_reactions,
            "pathway_count": len(pathways),
            "reaction_count": len(reactions),
        },
        created_at=datetime.now(timezone.utc).isoformat(),
    )


def _coefficient_for(
    result: EquationParseResult, compound_id: str, role: CompoundRole
) -> Optional[str]:
    items = result.substrates if role is CompoundRole.SUBSTRATE else result.products
    for item in items:
        if item.compound_id == compound_id:
            return item.coefficient
    return None


def _filtered(
    network: MetabolicNetwork, exclude_currency: bool
) -> Tuple[nx.DiGraph, nx.MultiDiGraph]:
    if not exclude_currency:
        return network.graph, network.projection
    kept = {
        node_id
        for node_id, attributes in network.graph.nodes(data=True)
        if not (
            attributes.get("kind") == NetworkNodeKind.METABOLITE.value
            and attributes.get("id") in network.currency_metabolites
        )
    }
    graph = network.graph.subgraph(kept).copy()
    projected_metabolites = {
        node_id
        for node_id, attributes in network.projection.nodes(data=True)
        if attributes.get("id") not in network.currency_metabolites
    }
    projection = network.projection.subgraph(projected_metabolites).copy()
    return graph, projection


def _normalise_metabolite(
    value: str, projection: nx.MultiDiGraph
) -> Optional[str]:
    identifier = value.strip()
    if identifier.startswith("m:"):
        identifier = identifier[2:]
    if identifier in projection:
        return identifier
    if f"C{identifier}" in projection:
        return f"C{identifier}"
    return None


def _make_step(
    source: str, target: str, data: Dict[str, Any], network: MetabolicNetwork
) -> RouteStep:
    reaction_id = data["reaction_id"]
    reaction = network.reactions.get(reaction_id)
    balance_status = network.balance.get(reaction_id, {}).get(
        "status", BalanceStatus.INSUFFICIENT_DATA.value
    )
    conflicts: List[str] = []
    comparison_statuses: List[str] = []
    if reaction is not None:
        for comparison in reaction.comparisons:
            status = str(comparison.get("status", "INSUFFICIENT_DATA"))
            if status not in comparison_statuses:
                comparison_statuses.append(status)
            if status == "CONFLICT":
                conflicts.append(str(comparison.get("rhea_id") or status))
    limitations: List[str] = []
    if data.get("unknown_direction"):
        limitations.append(
            "UNKNOWN arrow explored only in unknown_direction mode; "
            "not a confirmed transition"
        )
    if balance_status in (
        BalanceStatus.INSUFFICIENT_DATA.value,
        BalanceStatus.NOT_APPLICABLE.value,
    ):
        limitations.append(
            f"balance status {balance_status}; reaction not excluded automatically"
        )
    return RouteStep(
        source_metabolite=source,
        reaction_id=reaction_id,
        target_metabolite=target,
        coefficient_source=data.get("coefficient_source"),
        coefficient_target=data.get("coefficient_target"),
        direction_status=data.get("direction_status", "unknown"),
        reversible=bool(data.get("reversible")),
        unknown_direction=bool(data.get("unknown_direction")),
        balance_status=balance_status,
        comparison_statuses=comparison_statuses,
        kegg_rhea_conflicts=conflicts,
        ec_numbers=list(reaction.ec_numbers) if reaction is not None else [],
        limitations=limitations,
    )


def _route_quality(steps: Sequence[RouteStep]) -> RouteQuality:
    statuses = Counter(step.balance_status for step in steps)
    return RouteQuality(
        reaction_count=len(steps),
        intermediate_metabolite_count=max(0, len(steps) - 1),
        confirmed_direction_count=sum(
            step.direction_status.startswith("explicit") for step in steps
        ),
        reversible_count=sum(step.reversible for step in steps),
        unknown_direction_count=sum(step.unknown_direction for step in steps),
        unbalanced_count=statuses.get(BalanceStatus.UNBALANCED.value, 0),
        insufficient_data_count=statuses.get(BalanceStatus.INSUFFICIENT_DATA.value, 0)
        + statuses.get(BalanceStatus.NOT_APPLICABLE.value, 0),
        kegg_rhea_conflict_count=sum(
            len(step.kegg_rhea_conflicts) for step in steps
        ),
        comparison_status_counts=dict(
            sorted(
                Counter(
                    status
                    for step in steps
                    for status in step.comparison_statuses
                ).items()
            )
        ),
        ec_annotated_reaction_count=sum(bool(step.ec_numbers) for step in steps),
        notes=[
            "graph reachability is not evidence of physiological feasibility",
            "no probability score is assigned to this route",
            "comparison_status_counts use the existing KEGG/Rhea comparison statuses",
        ],
    )


def _route_from_steps(
    source: str,
    target: str,
    steps: Sequence[RouteStep],
    graph: nx.DiGraph,
    network: MetabolicNetwork,
) -> Route:
    metabolites = [source] + [step.target_metabolite for step in steps]
    node_ids = [f"m:{item}" for item in metabolites]
    for step in steps:
        node_ids.append(f"r:{step.reaction_id}")
    provenance = _node_provenance(graph, node_ids)
    limitations = _node_limitations(graph, node_ids)
    limitations.extend(
        limitation for step in steps for limitation in step.limitations
    )
    route = Route(
        source=source,
        target=target,
        metabolites=metabolites,
        reactions=[step.reaction_id for step in steps],
        steps=list(steps),
        quality=_route_quality(steps),
        provenance=provenance,
        limitations=list(dict.fromkeys(limitations)),
    )
    route.coefficient_delta = route_coefficient_balance(route)
    route.limitations.append(
        "coefficient_delta reports source/target stoichiometry only; "
        "element and charge verification is Stage 3.1"
    )
    return route


def _route_parameters(
    network: MetabolicNetwork,
    source: str,
    target: str,
    max_length: int,
    max_routes: int,
    exclude_currency: bool,
    excluded_reactions: Set[str],
    max_expansions: Optional[int] = None,
) -> Dict[str, Any]:
    return {
        "source": source,
        "target": target,
        "max_length": max_length,
        "max_routes": max_routes,
        "direction_mode": network.mode.value,
        "exclude_currency_metabolites": exclude_currency,
        "excluded_reactions": sorted(excluded_reactions),
        "max_expansions": _MAX_EXPANSIONS if max_expansions is None else max_expansions,
        "verified_balance": bool(network.balance),
    }


def _search_routes(
    network: MetabolicNetwork,
    source_value: str,
    target_value: str,
    max_length: int,
    max_routes: int,
    exclude_currency: bool,
    excluded_reactions: Set[str],
    shortest_only: bool,
    max_expansions: Optional[int] = None,
) -> RouteSearchResult:
    graph, projection = _filtered(network, exclude_currency)
    source = _normalise_metabolite(source_value, projection)
    target = _normalise_metabolite(target_value, projection)
    parameters = _route_parameters(
        network,
        source_value,
        target_value,
        max_length,
        max_routes,
        exclude_currency,
        excluded_reactions,
        max_expansions,
    )
    if source is None or target is None:
        return RouteSearchResult(
            limitations=[
                "source or target metabolite is absent from this curated network; "
                "absence here is not evidence of absence in nature"
            ],
            parameters=parameters,
        )

    work = deque([(source, [], {source}, set())])
    routes: List[Route] = []
    signatures: Set[Tuple[str, ...]] = set()
    expansion_limit = _MAX_EXPANSIONS if max_expansions is None else max_expansions
    expansions = 0
    truncated = False
    found_depth: Optional[int] = None

    while work:
        node, steps, visited, used = work.popleft() if shortest_only else work.pop()
        if shortest_only and found_depth is not None and len(steps) >= found_depth:
            break
        if expansions >= expansion_limit:
            truncated = True
            break
        expansions += 1
        if len(steps) >= max_length:
            continue
        for _, neighbour, _, data in projection.edges(node, keys=True, data=True):
            reaction_id = data["reaction_id"]
            if reaction_id in excluded_reactions or reaction_id in used:
                continue
            if neighbour in visited:
                continue
            next_steps = steps + [_make_step(node, neighbour, data, network)]
            if neighbour == target:
                signature = tuple(
                    item
                    for step in next_steps
                    for item in (step.source_metabolite, step.reaction_id)
                ) + (target,)
                if signature in signatures:
                    continue
                signatures.add(signature)
                routes.append(_route_from_steps(source, target, next_steps, graph, network))
                if shortest_only:
                    found_depth = len(next_steps)
                if len(routes) >= max_routes:
                    break
            elif shortest_only and found_depth is None:
                work.append(
                    (neighbour, next_steps, visited | {neighbour}, used | {reaction_id})
                )
            elif not shortest_only:
                work.append(
                    (neighbour, next_steps, visited | {neighbour}, used | {reaction_id})
                )
        if len(routes) >= max_routes:
            break

    routes.sort(key=lambda item: (len(item.reactions), item.reactions))
    node_ids: List[str] = []
    provenance: List[Provenance] = []
    for route in routes:
        for item in route.metabolites:
            node_id = f"m:{item}"
            if node_id not in node_ids:
                node_ids.append(node_id)
        for item in route.reactions:
            node_id = f"r:{item}"
            if node_id not in node_ids:
                node_ids.append(node_id)
        for item in route.provenance:
            if item not in provenance:
                provenance.append(item)
    limitations = list(network.limitations)
    if truncated:
        limitations.append(
            f"search stopped after {expansion_limit} expansions; "
            "results are incomplete and not a full route census"
        )
    if not routes:
        limitations.append(
            "no bounded route found under the selected direction mode; "
            "this is not proof that no biochemical path exists"
        )
    parameters = {**parameters, "expansions": expansions}
    return RouteSearchResult(
        routes=routes,
        node_ids=node_ids,
        provenance=provenance,
        limitations=list(dict.fromkeys(limitations)),
        parameters=parameters,
        truncated=truncated,
    )


def find_routes(
    network: MetabolicNetwork,
    source: str,
    target: str,
    max_length: int = 6,
    max_routes: int = 10,
    exclude_currency: bool = False,
    excluded_reactions: Optional[Iterable[str]] = None,
    max_expansions: Optional[int] = None,
) -> RouteSearchResult:
    """Bounded depth-first route search with cycle and expansion protection."""

    return _search_routes(
        network,
        source,
        target,
        max_length,
        max_routes,
        exclude_currency,
        set(excluded_reactions or []),
        shortest_only=False,
        max_expansions=max_expansions,
    )


def find_shortest_routes(
    network: MetabolicNetwork,
    source: str,
    target: str,
    max_length: int = 6,
    max_routes: int = 10,
    exclude_currency: bool = False,
    max_expansions: Optional[int] = None,
) -> RouteSearchResult:
    """Bounded breadth-first search; returns routes of the first found length."""

    return _search_routes(
        network,
        source,
        target,
        max_length,
        max_routes,
        exclude_currency,
        set(),
        shortest_only=True,
        max_expansions=max_expansions,
    )


def _reaction_segments(reactions: Sequence[str], baseline: Sequence[str]) -> Tuple[List[List[str]], List[List[str]]]:
    baseline_set = set(baseline)
    shared: List[List[str]] = []
    unique: List[List[str]] = []
    current: List[str] = []
    current_shared: Optional[bool] = None
    for rxn in reactions:
        is_shared = rxn in baseline_set
        if current_shared is None or is_shared != current_shared:
            if current:
                (shared if current_shared else unique).append(current)
            current = [rxn]
            current_shared = is_shared
        else:
            current.append(rxn)
    if current:
        (shared if current_shared else unique).append(current)
    return shared, unique


def find_alternative_routes(
    network: MetabolicNetwork,
    source: str,
    target: str,
    max_length: int = 6,
    max_routes: int = 10,
    exclude_currency: bool = False,
    baseline_reactions: Optional[Iterable[str]] = None,
    max_expansions: Optional[int] = None,
) -> RouteSearchResult:
    """Bounded k-shortest loopless-style alternative routes.

    Alternatives may share reactions with the baseline, but a reaction cannot
    repeat within one route. Results are deduplicated by reaction sequence and
    annotated with shared/unique reaction segments relative to baseline.
    """

    expansion_limit = _MAX_EXPANSIONS if max_expansions is None else max(1, max_expansions)
    if baseline_reactions is None:
        baseline_result = find_shortest_routes(
            network,
            source,
            target,
            max_length=max_length,
            max_routes=1,
            exclude_currency=exclude_currency,
            max_expansions=expansion_limit,
        )
        baseline_routes = baseline_result.routes
        baseline = list(baseline_routes[0].reactions) if baseline_routes else []
        truncated = baseline_result.truncated
    else:
        baseline = list(baseline_reactions)
        baseline_routes = []
        truncated = False

    params = {
        "source": source,
        "target": target,
        "max_length": max_length,
        "max_routes": max_routes,
        "exclude_currency": exclude_currency,
        "direction_mode": network.mode.value,
        "baseline_reactions": list(baseline),
        "max_expansions": expansion_limit,
        "method": "bounded k-shortest loopless",
        "excluded_reactions": [],  # compatibility: alternatives may share baseline reactions
    }
    if not baseline:
        result = RouteSearchResult(
            routes=[],
            node_ids=[],
            provenance=[],
            limitations=[
                "no baseline route available for alternative search",
                *network.limitations,
            ],
            parameters=params,
            truncated=truncated,
            baseline_reactions=[],
        )
        return result

    accepted: List[Route] = []
    accepted_keys: Set[Tuple[str, ...]] = set()

    def add_route(route: Route) -> bool:
        key = tuple(route.reactions)
        if not key or key in accepted_keys:
            return False
        shared, unique = _reaction_segments(route.reactions, baseline)
        route.shared_reaction_segments = shared
        route.unique_reaction_segments = unique
        accepted.append(route)
        accepted_keys.add(key)
        return True

    # include baseline as first route for context/dedup; final result can include
    # alternatives sharing reactions. Keep baseline first when present.
    if baseline_routes:
        add_route(baseline_routes[0])

    candidates: List[Tuple[Tuple[int, int, Tuple[str, ...]], Route]] = []
    candidate_keys: Set[Tuple[str, ...]] = set()
    expansions_used = 0

    def search_with_exclusions(excluded: Set[str]) -> RouteSearchResult:
        nonlocal expansions_used
        remaining = max(1, expansion_limit - expansions_used)
        res = find_routes(
            network,
            source,
            target,
            max_length=max_length,
            max_routes=max(1, max_routes),
            exclude_currency=exclude_currency,
            excluded_reactions=excluded,
            max_expansions=remaining,
        )
        used = int(res.parameters.get("expansions", remaining))
        expansions_used += min(used, remaining)
        return res

    # Seed candidates by deviating from baseline.
    for spur_idx in range(len(baseline)):
        excluded = {baseline[spur_idx]}
        res = search_with_exclusions(excluded)
        truncated = truncated or res.truncated
        for route in res.routes:
            key = tuple(route.reactions)
            if key in accepted_keys or key in candidate_keys:
                continue
            candidates.append(((len(route.reactions), len(candidates), key), route))
            candidate_keys.add(key)
        if expansions_used >= expansion_limit:
            truncated = True
            break

    # Yen-like expansion: pop shortest candidate, accept, generate deviations from it.
    candidates.sort(key=lambda item: item[0])
    while candidates and len(accepted) < max_routes and expansions_used < expansion_limit:
        _, route = candidates.pop(0)
        if tuple(route.reactions) in accepted_keys:
            continue
        add_route(route)
        if len(accepted) >= max_routes:
            break
        # Spur from accepted route
        for spur_idx in range(len(route.reactions)):
            root_reactions = set(route.reactions[:spur_idx])
            excluded = set(root_reactions)
            # remove edges that would recreate same root prefix among accepted paths
            for acc in accepted:
                if tuple(acc.reactions[:spur_idx]) == tuple(route.reactions[:spur_idx]) and spur_idx < len(acc.reactions):
                    excluded.add(acc.reactions[spur_idx])
            if spur_idx < len(route.reactions):
                excluded.add(route.reactions[spur_idx])
            res = search_with_exclusions(excluded)
            truncated = truncated or res.truncated
            for cand in res.routes:
                key = tuple(cand.reactions)
                if key in accepted_keys or key in candidate_keys:
                    continue
                # ensure candidate shares root prefix in reaction sequence where possible
                candidates.append(((len(cand.reactions), len(candidates), key), cand))
                candidate_keys.add(key)
            if expansions_used >= expansion_limit:
                truncated = True
                break
        candidates.sort(key=lambda item: item[0])

    # If we still have room and only baseline exists, try a broad search and annotate.
    if len(accepted) < max_routes and expansions_used < expansion_limit:
        res = search_with_exclusions(set())
        truncated = truncated or res.truncated
        for cand in sorted(res.routes, key=lambda r: (len(r.reactions), r.reactions)):
            if len(accepted) >= max_routes:
                break
            add_route(cand)

    # do not force baseline inclusion if caller passed explicit baseline reactions and it's absent
    final_routes = accepted[:max_routes]
    node_ids: List[str] = []
    provenance: List[Provenance] = []
    for r in final_routes:
        for m in r.metabolites:
            nid = f"m:{m}"
            if nid not in node_ids:
                node_ids.append(nid)
        for rxn in r.reactions:
            nid = f"r:{rxn}"
            if nid not in node_ids:
                node_ids.append(nid)
        for p in r.provenance:
            if p not in provenance:
                provenance.append(p)
    limitations = list(network.limitations)
    if truncated or expansions_used >= expansion_limit:
        truncated = True
        limitations.append(
            f"alternative route search stopped after {expansion_limit} expansions; results are incomplete"
        )
    return RouteSearchResult(
        routes=final_routes,
        node_ids=node_ids,
        provenance=provenance,
        limitations=list(dict.fromkeys(limitations)),
        parameters=params,
        truncated=truncated,
        baseline_reactions=baseline,
    )


def connected_components(
    network: MetabolicNetwork, exclude_currency: bool = False
) -> List[NetworkComponent]:
    graph, _ = _filtered(network, exclude_currency)
    undirected = graph.to_undirected()
    components: List[NetworkComponent] = []
    for nodes in sorted(nx.connected_components(undirected), key=lambda item: sorted(item)):
        node_ids = sorted(nodes)
        metabolites = sorted(
            graph.nodes[item]["id"]
            for item in node_ids
            if graph.nodes[item].get("kind") == NetworkNodeKind.METABOLITE.value
        )
        reactions = sorted(
            graph.nodes[item]["id"]
            for item in node_ids
            if graph.nodes[item].get("kind") == NetworkNodeKind.REACTION.value
        )
        components.append(
            NetworkComponent(
                node_ids=node_ids,
                metabolites=metabolites,
                reactions=reactions,
                provenance=_node_provenance(graph, node_ids),
                limitations=_node_limitations(graph, node_ids),
            )
        )
    return components


def components_report(network: MetabolicNetwork) -> Dict[str, Any]:
    return {
        "with_currency": [item.model_dump(mode="json") for item in connected_components(network, False)],
        "without_currency": [item.model_dump(mode="json") for item in connected_components(network, True)],
        "excluded_currency_metabolites": sorted(network.currency_metabolites),
        "limitations": list(network.limitations),
    }


def find_cycles(
    network: MetabolicNetwork,
    exclude_currency: bool = False,
    max_cycles: int = _MAX_CYCLES,
    max_length: int = _MAX_CYCLE_LENGTH,
) -> Tuple[List[NetworkCycle], bool]:
    graph, projection = _filtered(network, exclude_currency)
    simple = nx.DiGraph()
    for source, target, _, data in projection.edges(keys=True, data=True):
        if simple.has_edge(source, target):
            continue
        simple.add_edge(source, target, reaction_ids=[data["reaction_id"]])
        simple.edges[source, target]["reaction_ids"].append(data["reaction_id"])
        simple.edges[source, target]["reaction_ids"] = list(
            dict.fromkeys(simple.edges[source, target]["reaction_ids"])
        )
    cycles: List[NetworkCycle] = []
    truncated = False
    try:
        iterator = nx.simple_cycles(simple, length_bound=max_length)
    except TypeError:
        iterator = nx.simple_cycles(simple)
    for count, nodes in enumerate(iterator):
        if count >= max_cycles:
            truncated = True
            break
        if len(nodes) < 2:
            continue
        reaction_ids: List[str] = []
        statuses: List[str] = []
        for index, source in enumerate(nodes):
            target = nodes[(index + 1) % len(nodes)]
            if not simple.has_edge(source, target):
                continue
            reaction_ids.extend(simple.edges[source, target].get("reaction_ids", []))
            for data in projection.get_edge_data(source, target, default={}).values():
                if data.get("direction_status") not in statuses:
                    statuses.append(data["direction_status"])
        distinct = list(dict.fromkeys(reaction_ids))
        if len(distinct) < 2:
            # A reversible reaction alone is not a metabolic cycle.
            continue
        node_ids = [f"m:{item}" for item in nodes] + [f"r:{item}" for item in distinct]
        cycles.append(
            NetworkCycle(
                metabolites=list(nodes),
                reactions=distinct,
                direction_statuses=statuses,
                provenance=_node_provenance(graph, node_ids),
                limitations=[
                    "directed graph cycle is not proof of a working metabolic cycle",
                    *_node_limitations(graph, node_ids),
                ],
            )
        )
    return cycles, truncated


def cycles_report(network: MetabolicNetwork) -> Dict[str, Any]:
    with_currency, truncated_a = find_cycles(network, False)
    without_currency, truncated_b = find_cycles(network, True)
    return {
        "with_currency": [item.model_dump(mode="json") for item in with_currency],
        "without_currency": [item.model_dump(mode="json") for item in without_currency],
        "excluded_currency_metabolites": sorted(network.currency_metabolites),
        "truncated": truncated_a or truncated_b,
        "limitations": list(network.limitations),
    }


def find_dead_ends(
    network: MetabolicNetwork, exclude_currency: bool = False
) -> DeadEnds:
    graph, projection = _filtered(network, exclude_currency)
    produced_not_consumed: List[str] = []
    consumed_not_produced: List[str] = []
    no_usable: List[str] = []
    blocked: List[str] = []
    provenance: List[Provenance] = []
    for metabolite in sorted(projection.nodes):
        in_degree = projection.in_degree(metabolite)
        out_degree = projection.out_degree(metabolite)
        if in_degree and not out_degree:
            produced_not_consumed.append(metabolite)
        elif out_degree and not in_degree:
            consumed_not_produced.append(metabolite)
        elif not in_degree and not out_degree:
            no_usable.append(metabolite)
        node_id = f"m:{metabolite}"
        for item in _node_provenance(graph, [node_id]):
            if item not in provenance:
                provenance.append(item)
    for reaction_id, reaction in network.reactions.items():
        direction = reaction.equation_direction
        if direction is EquationDirection.UNKNOWN:
            for item in reaction.substrates + reaction.products:
                if (
                    item.compound_id not in blocked
                    and item.compound_id in projection
                ):
                    blocked.append(item.compound_id)
        elif direction is EquationDirection.BIDIRECTIONAL:
            continue
    return DeadEnds(
        produced_not_consumed=produced_not_consumed,
        consumed_not_produced=consumed_not_produced,
        no_usable_reactions=no_usable,
        blocked_by_unknown_direction=blocked,
        provenance=provenance,
        limitations=[
            "open network boundaries and incomplete data do not prove a biological dead end",
            *network.limitations,
        ],
    )


def dead_ends_report(network: MetabolicNetwork) -> Dict[str, Any]:
    with_currency = find_dead_ends(network, False)
    without_currency = find_dead_ends(network, True)
    return {
        "with_currency": with_currency.model_dump(mode="json"),
        "without_currency": without_currency.model_dump(mode="json"),
        "excluded_currency_metabolites": sorted(network.currency_metabolites),
    }


def analyze_gaps(network: MetabolicNetwork) -> GapReport:
    report = GapReport()
    for reaction_id, reaction in network.reactions.items():
        parsed = network.parsed[reaction_id]
        if parsed.errors or parsed.unknown_coefficients:
            report.unknown_participants.append(
                f"{reaction_id}: " + "; ".join(parsed.errors + parsed.unknown_coefficients)
            )
        if not reaction.ec_numbers:
            report.missing_ec.append(reaction_id)
        if reaction.equation_direction in (
            EquationDirection.UNKNOWN,
            EquationDirection.BIDIRECTIONAL,
        ):
            report.unconfirmed_direction.append(reaction_id)
        if not parsed.complete:
            report.incomplete_equations.append(reaction_id)
        balance = network.balance.get(reaction_id, {})
        if balance.get("status") in (
            BalanceStatus.INSUFFICIENT_DATA.value,
            BalanceStatus.NOT_APPLICABLE.value,
        ):
            report.insufficient_balance.append(reaction_id)
        if balance.get("status") == BalanceStatus.UNBALANCED.value:
            report.unbalanced_reactions.append(reaction_id)

    _, projection = _filtered(network, True)
    pairs: Set[Tuple[str, str]] = set()
    for component in connected_components(network, True):
        metabolites = component.metabolites
        for index, first in enumerate(metabolites):
            for second in metabolites[index + 1 :]:
                if projection.has_edge(first, second) or projection.has_edge(second, first):
                    continue
                pair = tuple(sorted((first, second)))
                if len(pairs) >= _MAX_GAP_PAIRS:
                    break
                pairs.add(pair)
            if len(pairs) >= _MAX_GAP_PAIRS:
                break
        if len(pairs) >= _MAX_GAP_PAIRS:
            break
    report.missing_links = [list(item) for item in sorted(pairs)]
    report.limitations = [
        "missing direct links are unobserved in this network, not proof of absent reactions",
        f"missing-link pairs are capped at {_MAX_GAP_PAIRS}; list is not exhaustive",
        *network.limitations,
    ]
    return report


def network_stats(network: MetabolicNetwork) -> NetworkStats:
    graph, projection = _filtered(network, False)
    cycles, cycles_truncated = find_cycles(network, False, max_cycles=_MAX_CYCLES)
    dead = find_dead_ends(network, False)
    components = connected_components(network, False)
    dead_count = len(
        set(
            dead.produced_not_consumed
            + dead.consumed_not_produced
            + dead.no_usable_reactions
        )
    )
    status_counts = Counter(item.get("status", "UNVERIFIED") for item in network.balance.values())
    limitations = list(network.limitations)
    if cycles_truncated:
        limitations.append(
            f"cycle count capped at {_MAX_CYCLES}; reported number is a lower bound"
        )
    return NetworkStats(
        reactions=sum(
            1
            for _, attributes in graph.nodes(data=True)
            if attributes.get("kind") == NetworkNodeKind.REACTION.value
        ),
        metabolites=sum(
            1
            for _, attributes in graph.nodes(data=True)
            if attributes.get("kind") == NetworkNodeKind.METABOLITE.value
        ),
        edges=graph.number_of_edges(),
        projection_edges=projection.number_of_edges(),
        components=len(components),
        cycles=len(cycles),
        dead_end_metabolites=dead_count,
        unknown_direction_reactions=sum(
            1
            for reaction in network.reactions.values()
            if reaction.equation_direction is EquationDirection.UNKNOWN
        ),
        usable_reactions=sum(
            1
            for _, attributes in graph.nodes(data=True)
            if attributes.get("kind") == NetworkNodeKind.REACTION.value
            and attributes.get("usable")
        ),
        incomplete_equations=sum(
            1 for item in network.parsed.values() if not item.complete
        ),
        balance_status_counts=dict(sorted(status_counts.items())),
        currency_metabolites=sorted(network.currency_metabolites),
        limitations=list(dict.fromkeys(limitations)),
    )


def _fraction(value: Optional[str]) -> Fraction:
    if value is None:
        return Fraction(0)
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError):
        return Fraction(0)


def route_coefficient_balance(route: Route) -> Dict[str, str]:
    """Per-element-independent coefficient sanity check for displayed steps.

    This is not element balancing; Stage 3.1 remains the only balance engine.
    """

    consumed = Counter()
    produced = Counter()
    for step in route.steps:
        consumed[step.source_metabolite] += _fraction(step.coefficient_source)
        produced[step.target_metabolite] += _fraction(step.coefficient_target)
    return {
        metabolite: str(produced[metabolite] - consumed[metabolite])
        for metabolite in sorted(set(consumed) | set(produced))
    }


def network_visualization_data(
    network: MetabolicNetwork,
    *,
    cycle_metabolites: Iterable[str] = (),
    cycle_reactions: Iterable[str] = (),
    dead_end_metabolites: Iterable[str] = (),
    title: str = "Metabolic network",
) -> Dict[str, Any]:
    """Serializable bipartite drawing data; the SVG layer remains escaping-only."""

    cycle_m = set(cycle_metabolites)
    cycle_r = set(cycle_reactions)
    dead = set(dead_end_metabolites)
    nodes: List[Dict[str, Any]] = []
    for node_id, attributes in network.graph.nodes(data=True):
        kind = attributes.get("kind")
        identifier = str(attributes.get("id", node_id))
        direction = attributes.get("equation_direction", "")
        nodes.append(
            {
                "id": node_id,
                "kind": kind,
                "identifier": identifier,
                "source": attributes.get("source", ""),
                "direction": direction,
                "reversible": direction
                == EquationDirection.BIDIRECTIONAL.value,
                "unknown": direction == EquationDirection.UNKNOWN.value,
                "cycle": (
                    identifier in cycle_m
                    if kind == NetworkNodeKind.METABOLITE.value
                    else identifier in cycle_r
                ),
                "dead_end": (
                    identifier in dead
                    if kind == NetworkNodeKind.METABOLITE.value
                    else False
                ),
                "label": identifier,
                "limitations": list(attributes.get("limitations", [])),
            }
        )

    edges: List[Dict[str, Any]] = []
    for source, target, attributes in network.graph.edges(data=True):
        reaction_id = (
            target[2:]
            if attributes.get("role") == "substrate"
            else source[2:]
        )
        direction = network.graph.nodes.get(f"r:{reaction_id}", {}).get(
            "equation_direction", EquationDirection.UNKNOWN.value
        )
        if direction == EquationDirection.BIDIRECTIONAL.value:
            arrow = "both"
        elif direction == EquationDirection.UNKNOWN.value:
            arrow = "none"
        elif direction == EquationDirection.RIGHT_TO_LEFT.value:
            arrow = "start" if attributes.get("role") == "substrate" else "end"
        else:
            arrow = "end"
        edges.append(
            {
                "source": source,
                "target": target,
                "role": attributes.get("role", ""),
                "coefficient": str(attributes.get("coefficient", "")),
                "arrow": arrow,
                "direction": direction,
                "reaction_id": reaction_id,
            }
        )
    return {
        "title": title,
        "nodes": nodes,
        "edges": edges,
        "legend": {
            "cycle_metabolites": sorted(cycle_m),
            "cycle_reactions": sorted(cycle_r),
            "dead_end_metabolites": sorted(dead),
            "unknown_direction_count": sum(
                item["unknown"]
                for item in nodes
                if item["kind"] == NetworkNodeKind.REACTION.value
            ),
        },
    }
