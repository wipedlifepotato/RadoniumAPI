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

from .models import BiochemicalReaction, PathwayRecord, StoichiometricItem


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
        for item in reaction.substrates:
            cid = "c:" + item.compound_id
            graph.add_node(cid, kind="metabolite")
            compounds.setdefault(cid, item)
            graph.add_edge(cid, rid)
        for item in reaction.products:
            cid = "c:" + item.compound_id
            graph.add_node(cid, kind="metabolite")
            compounds.setdefault(cid, item)
            graph.add_edge(rid, cid)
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
        f"direction: {_esc(pathway.direction.value)}</text>",
    ]

    for source, target in graph.edges:
        if source not in positions or target not in positions:
            continue
        x1, y1 = positions[source]
        x2, y2 = positions[target]
        edge_id = f"biochem-edge-{pathway_slug}-{_slug(source)}-{_slug(target)}"
        parts.append(
            f'<line id="{_esc(edge_id)}" class="biochem-edge" '
            f'x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            'marker-end="url(#biochem-arrow)"/>'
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
