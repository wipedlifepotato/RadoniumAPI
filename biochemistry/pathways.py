"""Known-pathway discovery from curated KEGG modules.

KEGG reference modules are organism-independent.  Direction statements come
from curated module names; physiological flux direction is only reported when
a protein-specific UniProt claim supports it.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import networkx as nx

from .models import (
    Capability,
    CompoundRole,
    EvidenceClaim,
    EvidenceStatus,
    IdentifiedCompound,
    PathwayDirection,
    PathwayRecord,
    PhysiologicalDirection,
    Provenance,
    SourceName,
)
from .models import EquationDirection
from .reactions import enrich_with_rhea, enrich_with_uniprot, reaction_from_kegg, target_role
from .structures import name_rank


def _as_provenance(items: List[Any]) -> List[Provenance]:
    return [
        item if isinstance(item, Provenance) else Provenance.model_validate(item)
        for item in items
    ]


def _module_direction(module_name: str, target_names: List[str]) -> Tuple[PathwayDirection, str]:
    """Read an explicit curated arrow in a KEGG module name."""

    if "=>" not in module_name:
        return PathwayDirection.UNKNOWN, ""
    left, right = module_name.split("=>", 1)
    lowered_left = left.lower()
    lowered_right = right.lower()
    matched = [name for name in target_names if name.strip()]
    in_left = any(name.lower() in lowered_left for name in matched)
    in_right = any(name.lower() in lowered_right for name in matched)
    if in_left and not in_right:
        return PathwayDirection.DEGRADATION, module_name
    if in_right and not in_left:
        return PathwayDirection.BIOSYNTHESIS, module_name
    return PathwayDirection.UNKNOWN, module_name


def _order_reactions(reactions: List[Any]) -> Tuple[List[Any], str, List[str]]:
    """Order by metabolite index, never by pairwise reaction comparison.

    Only unambiguous equation arrows create directed edges.  Reversible
    reactions are retained in an undirected graph for cycle reporting, but
    are never silently assigned a biological direction.
    """

    graph = nx.DiGraph()
    undirected = nx.Graph()
    producers: Dict[str, List[str]] = {}
    consumers: Dict[str, List[str]] = {}
    for reaction in reactions:
        graph.add_node(reaction.id)
        undirected.add_node(reaction.id)
        for item in reaction.products:
            producers.setdefault(item.compound_id, []).append(reaction.id)
        for item in reaction.substrates:
            consumers.setdefault(item.compound_id, []).append(reaction.id)
    for compound_id, sources in producers.items():
        for source in sources:
            for target in consumers.get(compound_id, []):
                if source == target:
                    continue
                undirected.add_edge(source, target)
                if (
                    next(
                        item
                        for item in reactions
                        if item.id == source
                    ).equation_direction
                    is EquationDirection.LEFT_TO_RIGHT
                ) or (
                    next(
                        item
                        for item in reactions
                        if item.id == target
                    ).equation_direction
                    is EquationDirection.RIGHT_TO_LEFT
                ):
                    graph.add_edge(source, target)

    status = "TOPOLOGICAL"
    cycle_nodes: List[str] = []
    try:
        order = list(nx.topological_sort(graph))
    except nx.NetworkXUnfeasible as exc:
        try:
            cycle_nodes = list(next(nx.simple_cycles(graph)))
        except Exception:
            cycle_nodes = []
        status = "CYCLIC"
        order = [reaction.id for reaction in reactions]
    else:
        # Multiple possible starts mean the curated equations do not determine
        # a single sequence.  Keep the source order but report ambiguity.
        indegrees = [graph.in_degree(node) for node in graph.nodes]
        if len(indegrees) > 1 and indegrees.count(0) > 1:
            status = "AMBIGUOUS"
    if not cycle_nodes and status == "TOPOLOGICAL":
        basis = nx.cycle_basis(undirected)
        if basis:
            cycle_nodes = basis[0]

    position = {identifier: index for index, identifier in enumerate(order)}
    ordered = sorted(reactions, key=lambda reaction: position.get(reaction.id, 10**6))
    return ordered, status, cycle_nodes


def find_pathways(
    compound: IdentifiedCompound,
    adapters: Dict[str, Any],
    max_pathways: int = 6,
    max_modules: int = 6,
    max_reactions: int = 6,
) -> Tuple[List[PathwayRecord], List[str]]:
    """Find curated pathways containing the identified KEGG compound."""

    limitations: List[str] = []
    kegg = adapters.get("KEGG")
    if kegg is None or not kegg.supports(Capability.PATHWAYS):
        return [], ["KEGG pathway source unavailable"]

    kegg_hits = [hit for hit in compound.hits if hit.source is SourceName.KEGG]
    needle = compound.query.lower()
    kegg_hits.sort(key=lambda hit: name_rank(hit.name, compound.query))
    kegg_hit = kegg_hits[0] if kegg_hits else None
    if kegg_hit is None:
        return [], [
            "no KEGG compound identifier found; known pathways cannot be "
            "looked up (absence is not evidence of absence)"
        ]

    kegg_id = kegg_hit.record_id.split(":", 1)[-1]
    target_names = [kegg_hit.name]
    target_ids = {kegg_id}
    target_reaction_ids: set = set()
    try:
        compound_record = kegg.get_compound(kegg_id)
        target_names.extend(
            name.rstrip(";") for name in compound_record.get("names", [])
        )
        target_ids.update(compound_record.get("related_ids", []))
        target_reaction_ids.update(compound_record.get("reaction_ids", []))
        for related_id in sorted(target_ids - {kegg_id}):
            related = kegg.get_compound(related_id)
            target_reaction_ids.update(related.get("reaction_ids", []))
    except Exception as exc:
        limitations.append(f"KEGG compound record unavailable: {exc}")

    try:
        pathway_ids = kegg.link_pathways(kegg_id)
    except Exception as exc:
        return [], [f"KEGG pathway lookup unavailable: {exc}"]

    records: List[PathwayRecord] = []
    for pathway_id in pathway_ids[:max_pathways]:
        try:
            pathway = kegg.get_pathway(pathway_id)
            module_ids = kegg.link_modules(pathway_id)
        except Exception as exc:
            limitations.append(f"KEGG pathway {pathway_id} unavailable: {exc}")
            continue

        selected = []
        direction = PathwayDirection.UNKNOWN
        direction_evidence: List[EvidenceClaim] = []
        organism_evidence: List[EvidenceClaim] = []
        module_provenance: List[Provenance] = []

        for module_id in module_ids[:max_modules]:
            try:
                module = kegg.get_module(module_id)
            except Exception as exc:
                limitations.append(f"KEGG module {module_id} unavailable: {exc}")
                continue
            direction_evidence.append(
                EvidenceClaim(
                    claim=f"KEGG module {module_id} name assertion: {module['name']}",
                    status=EvidenceStatus.DATABASE_CURATED,
                    provenance=_as_provenance(module.get("provenance", [])),
                    note="raw curated KEGG direction assertion; not proof of physiological flux",
                )
            )
            module_direction, arrow_name = _module_direction(
                module["name"], target_names
            )
            module_reactions = []
            seen_reaction_ids: set = set()
            for reference in module["reactions"][:max_reactions]:
                for reaction_id in reference["reaction_ids"]:
                    if reaction_id in seen_reaction_ids:
                        continue
                    seen_reaction_ids.add(reaction_id)
                    if target_reaction_ids and reaction_id not in target_reaction_ids:
                        continue
                    try:
                        raw = kegg.get_reaction(reaction_id)
                    except Exception as exc:
                        limitations.append(
                            f"KEGG reaction {reaction_id} unavailable: {exc}"
                        )
                        continue
                    if not any(
                        identifier in raw["equation"] for identifier in target_ids
                    ):
                        continue
                    reaction = reaction_from_kegg(raw)
                    for ec in reference["ec_numbers"]:
                        if ec not in reaction.ec_numbers:
                            reaction.ec_numbers.append(ec)
                    if uniprot := adapters.get("UniProt"):
                        enrich_with_uniprot(reaction, uniprot)
                    if rhea := adapters.get("Rhea"):
                        enrich_with_rhea(reaction, rhea, kegg_adapter=kegg)
                    module_reactions.append(reaction)
                    if len(module_reactions) >= max_reactions:
                        break
                if len(module_reactions) >= max_reactions:
                    break
            if not module_reactions:
                continue
            selected.extend(module_reactions)
            module_provenance.extend(_as_provenance(module.get("provenance", [])))
            complete = module.get("complete_organisms", [])
            if complete:
                names = [
                    item.get("name") or item.get("code", "")
                    for item in complete[:5]
                ]
                organism_evidence.append(
                    EvidenceClaim(
                        claim=(
                            f"KEGG module {module_id} is marked complete in: "
                            + ", ".join(names)
                        ),
                        status=EvidenceStatus.DATABASE_CURATED,
                        provenance=_as_provenance(module.get("provenance", [])),
                        note=(
                            "curated module completeness, not experimental proof "
                            "for a particular sample"
                        ),
                    )
                )
            if module_direction is not PathwayDirection.UNKNOWN:
                if arrow_name:
                    direction_evidence.append(
                        EvidenceClaim(
                            claim=f"KEGG module {module_id}: {arrow_name}",
                            status=EvidenceStatus.DATABASE_CURATED,
                            provenance=_as_provenance(module.get("provenance", [])),
                            note=(
                                "curated module name expresses an intended "
                                "direction, not a measured metabolic flux"
                            ),
                        )
                    )
            if len(selected) >= max_reactions:
                break

        if not selected:
            continue
        selected, order_status, cycle_nodes = _order_reactions(selected)
        selected = selected[:max_reactions]

        # Pathway-level direction is only assigned when curated equations all
        # agree and none is reversible.  The original KEGG module arrow is kept
        # as a separate provenance claim below.
        equation_directions = {item.equation_direction for item in selected}
        if (
            len(equation_directions) == 1
            and EquationDirection.BIDIRECTIONAL not in equation_directions
        ):
            only_direction = equation_directions.pop()
            if only_direction is EquationDirection.LEFT_TO_RIGHT:
                direction = PathwayDirection.DEGRADATION
            elif only_direction is EquationDirection.RIGHT_TO_LEFT:
                direction = PathwayDirection.BIOSYNTHESIS
        roles = {
            next(
                (
                    target_role(reaction, identifier)
                    for identifier in sorted(target_ids)
                    if target_role(reaction, identifier) is not CompoundRole.UNKNOWN
                ),
                CompoundRole.UNKNOWN,
            )
            for reaction in selected
        }
        if roles == {CompoundRole.PRODUCT}:
            role = CompoundRole.PRODUCT
        elif roles == {CompoundRole.SUBSTRATE}:
            role = CompoundRole.SUBSTRATE
        elif roles & {CompoundRole.SUBSTRATE, CompoundRole.PRODUCT}:
            role = CompoundRole.BOTH
        else:
            role = CompoundRole.UNKNOWN

        intermediates: List[str] = []
        for reaction in selected:
            for item in reaction.substrates + reaction.products:
                if (
                    item.compound_id not in target_ids
                    and item.compound_id not in intermediates
                ):
                    intermediates.append(item.compound_id)

        records.append(
            PathwayRecord(
                id=pathway["id"],
                name=pathway["name"],
                source=SourceName.KEGG,
                description=pathway.get("description"),
                scope="reference (organism not selected)",
                reactions=selected,
                reaction_order_status=order_status,
                cycle_nodes=cycle_nodes,
                intermediates=intermediates,
                target_role=role,
                direction=direction,
                direction_claims=direction_evidence,
                organism_claims=organism_evidence,
                provenance=_as_provenance(pathway.get("provenance", []))
                + module_provenance,
                limitations=[
                    "KEGG reference modules are organism-independent",
                    "reaction presence in a reference module is curation, not "
                    "proof that the pathway operates in a particular cell",
                    f"reaction order status: {order_status}",
                ]
                + (
                    [
                        "topological order is not established; cycle involving "
                        + ", ".join(cycle_nodes)
                    ]
                    if cycle_nodes
                    else []
                ),
            )
        )

    if not records:
        limitations.append(
            "no curated KEGG pathway with reactions containing this compound "
            "was found; this does not prove absence in nature"
        )
    return records, limitations
