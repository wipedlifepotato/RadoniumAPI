"""Deterministic, server-side SVG for curated pathways.

Safety rules:
* every string from an external database is XML-escaped;
* node/edge identifiers are stable slugs derived from source record IDs;
* no detail payload is embedded, so untrusted text cannot become markup;
* the frontend opens details through dedicated API endpoints using the
  ``data-kind``/``data-id`` attributes.
"""
from __future__ import annotations

import re
from html import escape
from typing import Any, Dict, List, Tuple

import networkx as nx

from .models import (
    BiochemicalReaction,
    EquationDirection,
    PathwayRecord,
    StoichiometricItem,
)


def _esc(value: Any) -> str:
    return escape(str(value), quote=True)


def _slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]", "_", value).strip("_") or "unknown"


def _short(value: str, length: int = 16) -> str:
    return value if len(value) <= length else value[: length - 1] + "…"


def _build_graph(
    pathway: PathwayRecord,
) -> Tuple[nx.DiGraph, Dict[str, StoichiometricItem], Dict[str, BiochemicalReaction]]:
    graph = nx.DiGraph()
    compounds: Dict[str, StoichiometricItem] = {}
    reactions: Dict[str, BiochemicalReaction] = {}

    for reaction in pathway.reactions:
        rid = "r:" + reaction.id
        graph.add_node(rid, kind="reaction")
        reactions[rid] = reaction
        direction = reaction.equation_direction
        # Unknown direction is not reversible: edges are needed only for a
        # stable layout and must not render an arrow claim.
        arrow = "none"
        if direction is EquationDirection.BIDIRECTIONAL:
            arrow = "both"
        elif direction in (
            EquationDirection.LEFT_TO_RIGHT,
            EquationDirection.RIGHT_TO_LEFT,
        ):
            arrow = "one"
        for item in reaction.substrates:
            cid = "c:" + item.compound_id
            graph.add_node(cid, kind="metabolite")
            compounds.setdefault(cid, item)
            if direction is EquationDirection.RIGHT_TO_LEFT:
                graph.add_edge(rid, cid, arrow=arrow)
            else:
                graph.add_edge(cid, rid, arrow=arrow)
        for item in reaction.products:
            cid = "c:" + item.compound_id
            graph.add_node(cid, kind="metabolite")
            compounds.setdefault(cid, item)
            if direction is EquationDirection.RIGHT_TO_LEFT:
                graph.add_edge(cid, rid, arrow=arrow)
            else:
                graph.add_edge(rid, cid, arrow=arrow)
    return graph, compounds, reactions


def _layout(graph: nx.DiGraph) -> Dict[str, Tuple[float, float]]:
    try:
        order = list(nx.topological_sort(graph))
    except nx.NetworkXUnfeasible:
        order = list(graph.nodes)
    if not order:
        return {}
    xs = {node: 90.0 + index * 170.0 for index, node in enumerate(order)}
    ys = {
        node: 55.0 if node.startswith("c:") else 180.0
        for node in order
    }
    return {node: (xs[node], ys[node]) for node in order}


def _reaction_caption(reaction: BiochemicalReaction) -> str:
    return ", ".join(reaction.ec_numbers[:2]) or "no EC"


def render_pathway_svg(pathway: PathwayRecord) -> str:
    """Render one pathway with stable, clickable node and edge IDs."""

    graph, compounds, reactions = _build_graph(pathway)
    positions = _layout(graph)
    if not positions:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 120">'
            '<text x="20" y="60" class="biochem-empty">'
            "No curated reactions to display"
            "</text></svg>"
        )

    width = max(900, int(max(x for x, _ in positions.values()) + 160))
    height = 260
    pathway_slug = _slug(pathway.id)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="100%" role="img" aria-label="{_esc(pathway.name)}">',
        "<defs>"
        '<marker id="biochem-arrow" viewBox="0 0 10 10" refX="9" refY="5" '
        'markerWidth="6" markerHeight="6" orient="auto-start-reverse">'
        '<path d="M 0 0 L 10 5 L 0 10 z" fill="#5b6573"/>'
        "</marker>"
        "</defs>",
        f'<text x="18" y="26" class="biochem-title">'
        f"{_esc(pathway.name)} [{_esc(pathway.id)}]</text>",
        f'<text x="18" y="44" class="biochem-meta">'
        f"{_esc(pathway.source.value)} · {_esc(pathway.scope)} · "
        f"target role: {_esc(pathway.target_role.value)} · "
        f"direction: {_esc(pathway.direction.value)} · "
        f"order: {_esc(pathway.reaction_order_status)}</text>",
    ]

    for source, target, attributes in graph.edges(data=True):
        if source not in positions or target not in positions:
            continue
        x1, y1 = positions[source]
        x2, y2 = positions[target]
        edge_id = f"biochem-edge-{pathway_slug}-{_slug(source)}-{_slug(target)}"
        arrow = attributes.get("arrow", "none")
        if arrow == "both":
            markers = (
                ' marker-start="url(#biochem-arrow)" '
                'marker-end="url(#biochem-arrow)"'
            )
        elif arrow == "one":
            markers = ' marker-end="url(#biochem-arrow)"'
        else:
            markers = ""
        parts.append(
            f'<line id="{_esc(edge_id)}" class="biochem-edge" '
            f'x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"'
            f'{markers}/>'
        )

    for node, (x, y) in positions.items():
        if node.startswith("c:"):
            item = compounds.get(node)
            if item is None:
                continue
            node_id = (
                f"biochem-node-{pathway_slug}-metabolite-{_slug(item.compound_id)}"
            )
            parts.extend(
                [
                    f'<g id="{_esc(node_id)}" class="biochem-node biochem-metabolite" '
                    f'data-kind="metabolite" data-id="{_esc(item.compound_id)}" '
                    f'data-pathway="{_esc(pathway.id)}" tabindex="0" role="button" '
                    f'aria-label="{_esc(item.name or item.compound_id)}">',
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="21"/>',
                    f'<text x="{x:.1f}" y="{y + 4:.1f}" '
                    f'class="biochem-node-label">{_esc(_short(item.compound_id, 8))}</text>',
                    f'<text x="{x:.1f}" y="{y + 38:.1f}" '
                    f'class="biochem-caption">{_esc(_short(item.name or item.compound_id))}</text>',
                    "</g>",
                ]
            )
        else:
            reaction = reactions.get(node)
            if reaction is None:
                continue
            node_id = (
                f"biochem-node-{pathway_slug}-reaction-{_slug(reaction.id)}"
            )
            parts.extend(
                [
                    f'<g id="{_esc(node_id)}" class="biochem-node biochem-reaction" '
                    f'data-kind="reaction" data-id="{_esc(reaction.id)}" '
                    f'data-direction="{_esc(reaction.equation_direction.value)}" '
                    f'data-reversible="{str(reaction.equation_direction is EquationDirection.BIDIRECTIONAL).lower()}" '
                    f'data-unknown="{str(reaction.equation_direction is EquationDirection.UNKNOWN).lower()}" '
                    f'data-pathway="{_esc(pathway.id)}" tabindex="0" role="button" '
                    f'aria-label="{_esc(reaction.name or reaction.id)}">',
                    f'<rect x="{x - 44:.1f}" y="{y - 20:.1f}" width="88" '
                    'height="40" rx="7"/>',
                    f'<text x="{x:.1f}" y="{y + 4:.1f}" '
                    f'class="biochem-node-label">{_esc(reaction.id)}</text>',
                    f'<text x="{x:.1f}" y="{y + 38:.1f}" '
                    f'class="biochem-caption">{_esc(_reaction_caption(reaction))}</text>',
                    "</g>",
                ]
            )

    parts.append("</svg>")
    return "".join(parts)


def render_pathways(pathways: List[PathwayRecord]) -> List[Dict[str, Any]]:
    """Attach one SVG per pathway without mutating the source records."""

    return [
        {**item.model_dump(mode="json"), "svg": render_pathway_svg(item)}
        for item in pathways
    ]


def render_network_svg(payload: Dict[str, Any]) -> str:
    """Render a bipartite network view supplied by ``network_visualization_data``.

    All external text is escaped.  Stable IDs are derived from node/edge identity
    plus a deterministic edge index; no detail payload is embedded in markup.
    """

    nodes = payload.get("nodes", [])
    edges = payload.get("edges", [])
    if not nodes:
        return (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 120">'
            '<text x="20" y="60" class="biochem-empty">'
            "No curated reactions to display"
            "</text></svg>"
        )

    grouped: Dict[str, List[Dict[str, Any]]] = {"metabolite": [], "reaction": []}
    for node in nodes:
        kind = str(node.get("kind", ""))
        if kind in grouped:
            grouped[kind].append(node)
    positions: Dict[str, Tuple[float, float]] = {}
    for kind, entries in grouped.items():
        y = 60.0 if kind == "metabolite" else 220.0
        for index, node in enumerate(entries):
            positions[str(node.get("id"))] = (90.0 + index * 145.0, y)
    width = max(
        900,
        int(max((x for x, _ in positions.values()), default=0) + 140),
    )
    height = 320
    title = str(payload.get("title", "Metabolic network"))
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="100%" role="img" aria-label="{_esc(title)}">',
        "<defs>"
        '<marker id="biochem-network-arrow" viewBox="0 0 10 10" refX="9" refY="5" '
        'markerWidth="6" markerHeight="6" orient="auto-start-reverse">'
        '<path d="M 0 0 L 10 5 L 0 10 z" fill="#5b6573"/>'
        "</marker>"
        "</defs>",
        f'<text x="18" y="26" class="biochem-title">{_esc(title)}</text>',
    ]

    for index, edge in enumerate(edges):
        source = str(edge.get("source", ""))
        target = str(edge.get("target", ""))
        if source not in positions or target not in positions:
            continue
        x1, y1 = positions[source]
        x2, y2 = positions[target]
        arrow = str(edge.get("arrow", "none"))
        if arrow == "both":
            markers = (
                ' marker-start="url(#biochem-network-arrow)" '
                'marker-end="url(#biochem-network-arrow)"'
            )
        elif arrow == "start":
            markers = ' marker-start="url(#biochem-network-arrow)"'
        elif arrow == "end":
            markers = ' marker-end="url(#biochem-network-arrow)"'
        else:
            markers = ""
        edge_id = (
            f"biochem-network-edge-{_slug(source)}-{_slug(target)}-{index}"
        )
        parts.append(
            f'<line id="{_esc(edge_id)}" class="biochem-edge" '
            f'data-role="{_esc(edge.get("role", ""))}" '
            f'data-reaction="{_esc(edge.get("reaction_id", ""))}" '
            f'x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"'
            f'{markers}/>'
        )

    for node in nodes:
        node_id = str(node.get("id", ""))
        if node_id not in positions:
            continue
        x, y = positions[node_id]
        identifier = str(node.get("identifier", node_id))
        kind = str(node.get("kind", ""))
        classes = ["biochem-node"]
        classes.append(
            "biochem-metabolite" if kind == "metabolite" else "biochem-reaction"
        )
        if node.get("cycle"):
            classes.append("biochem-cycle")
        if node.get("dead_end"):
            classes.append("biochem-dead-end")
        if node.get("unknown"):
            classes.append("biochem-unknown-direction")
        stable_id = f"biochem-network-node-{_slug(node_id)}"
        direction = str(node.get("direction", "UNKNOWN"))
        caption_bits = [direction]
        if node.get("reversible"):
            caption_bits.append("reversible")
        if node.get("unknown"):
            caption_bits.append("unknown direction")
        if node.get("cycle"):
            caption_bits.append("cycle")
        if node.get("dead_end"):
            caption_bits.append("dead end")
        caption = " · ".join(caption_bits)
        parts.extend(
            [
                f'<g id="{_esc(stable_id)}" class="{" ".join(classes)}" '
                f'data-kind="{_esc(kind)}" data-id="{_esc(identifier)}" '
                f'data-direction="{_esc(direction)}" '
                f'data-reversible="{str(bool(node.get("reversible"))).lower()}" '
                f'data-unknown="{str(bool(node.get("unknown"))).lower()}" '
                f'role="img" aria-label="{_esc(identifier)}: {_esc(caption)}">',
                (
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="20"/>'
                    if kind == "metabolite"
                    else f'<rect x="{x - 40:.1f}" y="{y - 18:.1f}" '
                    f'width="80" height="36" rx="6"/>'
                ),
                f'<text x="{x:.1f}" y="{y + 4:.1f}" '
                f'class="biochem-node-label">{_esc(_short(identifier, 9))}</text>',
                f'<text x="{x:.1f}" y="{y + 34:.1f}" '
                f'class="biochem-caption">{_esc(_short(caption, 28))}</text>',
                "</g>",
            ]
        )

    parts.append("</svg>")
    return "".join(parts)
