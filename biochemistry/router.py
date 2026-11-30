"""Additive API for known biochemical pathways.

Source failures are degraded, not fatal: a response always reports which
sources were available, what was retrieved and why the result is incomplete.
"""
from __future__ import annotations

import hashlib
import json
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from typing import Any, Dict, Iterator, Literal, Optional
from uuid import uuid4

from fastapi import APIRouter, Depends, HTTPException, Query

from i18n import get_lang, get_text

from .balance import balance_reaction
from .databases import ADAPTERS
from .models import IdentifiedCompound, PathwayRecord, SourceStatus
from .network import (
    DirectionMode,
    analyze_gaps,
    build_network,
    components_report,
    connected_components,
    cycles_report,
    dead_ends_report,
    find_alternative_routes,
    find_cycles,
    find_dead_ends,
    find_routes,
    find_shortest_routes,
    network_stats,
    network_visualization_data,
)
from .fba import FBARequest, FBAService
from .organism_network import OrganismNetworkService
from .organism_store import OrganismStore
from .pathways import find_pathways
from .structures import identify
from .visualization import render_network_svg, render_pathways

router = APIRouter(prefix="/api/biochemistry", tags=["biochemistry"])

_adapter_override: Optional[Dict[str, Any]] = None
# Analysis snapshots let the UI open details without repeating identification
# and pathway discovery.  Kept small and process-local by design.
_analyses: Dict[str, Dict[str, Any]] = {}
_MAX_ANALYSES = 20
# Stage 3.2 networks are immutable per input fingerprint.  Traversals never
# touch adapters; balance data is resolved before the graph is cached.
_network_cache: Dict[str, Any] = {}
_MAX_NETWORK_CACHE = 8
_source_cache: Dict[str, tuple[list[PathwayRecord], list[str], list[Dict[str, Any]], str]] = {}
_MAX_SOURCE_CACHE = 8
_organism_store = OrganismStore()
_organism_service = OrganismNetworkService(_organism_store)
_fba_service = FBAService(organism_store=_organism_store)

_LABEL_KEYS = (
    "biochemistry.title",
    "biochemistry.subtitle",
    "biochemistry.placeholder",
    "biochemistry.analyze",
    "biochemistry.examples",
    "biochemistry.sources",
    "biochemistry.identification",
    "biochemistry.pathways",
    "biochemistry.no_pathways",
    "biochemistry.details",
    "biochemistry.close",
    "biochemistry.incomplete",
    "biochemistry.source_unavailable",
    "biochemistry.structure_identity_only",
    "biochemistry.reaction_details",
    "biochemistry.metabolite_details",
    "biochemistry.equation_direction",
    "biochemistry.physiological_direction",
    "biochemistry.provenance",
    "biochemistry.limitations",
)


def set_adapters(adapters: Optional[Dict[str, Any]]) -> None:
    """Inject adapters (offline tests) or restore live adapters with None."""

    global _adapter_override
    _adapter_override = adapters


@contextmanager
def _source_adapters() -> Iterator[Dict[str, Any]]:
    if _adapter_override is not None:
        yield _adapter_override
        return
    adapters = {name: adapter_class() for name, adapter_class in ADAPTERS.items()}
    try:
        yield adapters
    finally:
        for adapter in adapters.values():
            adapter.close()


def _statuses(adapters: Dict[str, Any]) -> list[SourceStatus]:
    return [adapter.status() for adapter in adapters.values()]


def _status_payload(statuses: list[SourceStatus]) -> list[Dict[str, Any]]:
    return [status.model_dump(mode="json") for status in statuses]


def _incomplete(statuses: list[SourceStatus], limitations: list[str]) -> bool:
    return bool(limitations) or any(not status.available for status in statuses)


def _dedupe(items: list[str]) -> list[str]:
    return list(dict.fromkeys(items))


def _collect_limitations(pathways: list[Any]) -> list[str]:
    """Legacy flat list (backward compat). Prefer _collect_limitation_items."""
    return [i["message"] for i in _collect_limitation_items(pathways)]


def _collect_limitation_items(pathways: list[Any]) -> list[Dict[str, Any]]:
    items: list[Dict[str, Any]] = []
    seen: set[tuple[str, str, str]] = set()

    def add(scope: str, object_type: str, object_id: str, message: Any, source: str = "") -> None:
        msg = str(message).strip()
        if not msg:
            return
        key = (scope, object_id, msg)
        if key in seen:
            return
        seen.add(key)
        items.append({
            "scope": scope,  # global|pathway|reaction|enzyme|metabolite|claim
            "object_type": object_type,
            "object_id": object_id,
            "source": source,
            "message": msg,
        })

    for pathway in pathways:
        for lim in getattr(pathway, "limitations", []) or []:
            add("pathway", "pathway", pathway.id, lim, str(getattr(pathway.source, "value", pathway.source)))
        for reaction in getattr(pathway, "reactions", []) or []:
            for lim in getattr(reaction, "limitations", []) or []:
                add("reaction", "reaction", reaction.id, lim, str(getattr(reaction.source, "value", reaction.source)))
            for enz in getattr(reaction, "enzymes", []) or []:
                for lim in getattr(enz, "limitations", []) or []:
                    add("enzyme", "enzyme", enz.accession, lim, "UniProt")
                for claim in getattr(enz, "catalytic_claims", []) or []:
                    for prov in getattr(claim, "provenance", []) or []:
                        for lim in getattr(prov, "limitations", []) or []:
                            add("claim", "claim", f"{enz.accession}:{claim.ec_number}", lim, str(getattr(prov.source, "value", prov.source)))
    return items


def _status_explanation(status: Any) -> str:
    s = str(getattr(status, "value", status) or "").upper()
    return {
        "IDENTIFIED": "Structure identity confirmed by explicit identifier/structure match; not biochemical evidence.",
        "NAME_MATCH": "Matched by name only; structure/identity may be ambiguous.",
        "DATABASE_CURATED": "Curated by source database; still requires context-specific interpretation.",
        "UNKNOWN": "No confirmed assertion available from sources.",
        "INSUFFICIENT_DATA": "Required data is missing or incomplete for a confident conclusion.",
        "AMBIGUOUS": "Multiple plausible interpretations exist; no single answer selected automatically.",
    }.get(s, "Status reported by upstream source/analysis.")


def _claim_view(claim: Any) -> Dict[str, Any]:
    if hasattr(claim, "model_dump"):
        d = claim.model_dump(mode="json")
    elif isinstance(claim, dict):
        d = dict(claim)
    else:
        d = {"claim": str(claim)}
    provs = d.get("provenance") or []
    d["status_explanation"] = _status_explanation(d.get("status"))
    d["provenance"] = provs
    return d


def _provenance_view(prov: Any) -> Dict[str, Any]:
    d = prov.model_dump(mode="json") if hasattr(prov, "model_dump") else dict(prov)
    d["status_explanation"] = _status_explanation(d.get("identification_status") or d.get("status"))
    return d


def _store_analysis(payload: Dict[str, Any]) -> str:
    analysis_id = uuid4().hex
    _analyses[analysis_id] = {
        **payload,
        "analysis_id": analysis_id,
        "created_at": datetime.now(timezone.utc).isoformat(),
    }
    if len(_analyses) > _MAX_ANALYSES:
        oldest = next(iter(_analyses))
        _analyses.pop(oldest, None)
    return analysis_id


def _network_fingerprint(
    pathways: list[PathwayRecord],
    *,
    query: str,
    analysis_id: Optional[str],
    mode: DirectionMode,
    max_reactions: int,
    verify_balance: bool,
) -> str:
    raw = {
        "query": query,
        "analysis_id": analysis_id,
        "mode": mode.value,
        "max_reactions": max_reactions,
        "verify_balance": verify_balance,
        "pathways": [
            {
                "id": pathway.id,
                "reactions": [
                    {
                        "id": reaction.id,
                        "equation": reaction.equation,
                        "direction": reaction.equation_direction.value,
                        "comparisons": [
                            item.get("status")
                            for item in reaction.comparisons
                        ],
                    }
                    for reaction in pathway.reactions
                ],
            }
            for pathway in pathways
        ],
    }
    return hashlib.sha256(
        json.dumps(raw, sort_keys=True, default=str).encode("utf-8")
    ).hexdigest()


def _network_source(
    q: str,
    analysis_id: Optional[str],
    adapters: Dict[str, Any],
) -> tuple[list[PathwayRecord], list[str], list[Dict[str, Any]], str]:
    """Reuse a stored analysis when requested; otherwise build a fresh source set."""

    if analysis_id is not None:
        snapshot = _analyses.get(analysis_id)
        if snapshot is None:
            raise HTTPException(status_code=404, detail="analysis snapshot not found")
        pathways = [
            PathwayRecord.model_validate(item)
            for item in snapshot.get("pathways", [])
        ]
        return (
            pathways,
            list(snapshot.get("limitations", [])),
            list(snapshot.get("sources", [])),
            analysis_id,
        )

    cached = _source_cache.get(q)
    if cached is not None:
        return cached

    statuses = _statuses(adapters)
    limitations: list[str] = []
    try:
        compound = identify(q, adapters)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        compound = IdentifiedCompound(query=q, query_kind="unknown")
        limitations.append(f"identification incomplete: {exc}")
    limitations.extend(compound.limitations)

    pathways: list[PathwayRecord] = []
    try:
        records, pathway_limitations = find_pathways(
            compound, adapters, max_pathways=6, max_modules=6, max_reactions=12
        )
        pathways = records
        limitations.extend(pathway_limitations)
        limitations.extend(_collect_limitations(pathways))
    except Exception as exc:
        limitations.append(f"pathway discovery incomplete: {exc}")

    limitations = _dedupe(limitations)
    payload = {
        "query": q,
        "compound": compound.model_dump(mode="json"),
        "pathways": render_pathways(pathways),
        "sources": _status_payload(statuses),
        "limitations": limitations,
        "incomplete": _incomplete(statuses, limitations),
    }
    new_id = _store_analysis(payload)
    result = (pathways, limitations, _status_payload(statuses), new_id)
    _source_cache[q] = result
    if len(_source_cache) > _MAX_SOURCE_CACHE:
        _source_cache.pop(next(iter(_source_cache)))
    return result


def _get_network(
    q: str,
    analysis_id: Optional[str],
    adapters: Dict[str, Any],
    mode: DirectionMode,
    max_reactions: int,
    verify_balance: bool,
) -> tuple[Any, list[str], list[Dict[str, Any]], str]:
    pathways, limitations, sources, source_id = _network_source(
        q, analysis_id, adapters
    )
    fingerprint = _network_fingerprint(
        pathways,
        query=q,
        analysis_id=analysis_id,
        mode=mode,
        max_reactions=max_reactions,
        verify_balance=verify_balance,
    )
    network = _network_cache.get(fingerprint)
    if network is None:
        network = build_network(
            pathways,
            adapters=adapters if verify_balance else None,
            mode=mode,
            verify_balance=verify_balance,
            max_reactions=max_reactions,
        )
        _network_cache[fingerprint] = network
        if len(_network_cache) > _MAX_NETWORK_CACHE:
            _network_cache.pop(next(iter(_network_cache)))
    return network, limitations, sources, source_id


def _aggregate_provenance(network: Any) -> list[Dict[str, Any]]:
    seen: set[str] = set()
    result: list[Dict[str, Any]] = []
    for _, attributes in network.graph.nodes(data=True):
        for item in attributes.get("provenance", []):
            payload = item.model_dump(mode="json") if hasattr(item, "model_dump") else dict(item)
            key = json.dumps(payload, sort_keys=True, default=str)
            if key not in seen:
                seen.add(key)
                result.append(payload)
    return result


def _cycle_identifiers(cycles: list[Dict[str, Any]]) -> tuple[list[str], list[str]]:
    metabolites: list[str] = []
    reactions: list[str] = []
    for cycle in cycles:
        for item in cycle.get("metabolites", []):
            if item not in metabolites:
                metabolites.append(item)
        for item in cycle.get("reactions", []):
            if item not in reactions:
                reactions.append(item)
    return metabolites, reactions


def _dead_end_identifiers(report: Dict[str, Any]) -> list[str]:
    result: list[str] = []
    for key in (
        "produced_not_consumed",
        "consumed_not_produced",
        "no_usable_reactions",
        "blocked_by_unknown_direction",
    ):
        for item in report.get(key, []):
            if item not in result:
                result.append(item)
    return result


def _network_response(
    network: Any,
    source_limitations: list[str],
    sources: list[Dict[str, Any]],
    analysis_id: str,
    payload: Any,
    started: float,
    *,
    cycles: Optional[list[Dict[str, Any]]] = None,
    dead_ends: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    body = (
        payload.model_dump(mode="json")
        if hasattr(payload, "model_dump")
        else dict(payload)
    )
    limitations = _dedupe(
        [*source_limitations, *network.limitations, *body.get("limitations", [])]
    )
    cycle_items = cycles if cycles is not None else (body.get("cycles") or [])
    dead_items = dead_ends
    if dead_items is None:
        candidate = body.get("with_currency")
        dead_items = candidate if isinstance(candidate, dict) else {}
    cycle_metabolites, cycle_reactions = _cycle_identifiers(cycle_items)
    svg_payload = network_visualization_data(
        network,
        cycle_metabolites=cycle_metabolites,
        cycle_reactions=cycle_reactions,
        dead_end_metabolites=_dead_end_identifiers(dead_items),
        title=f"Network analysis {analysis_id[:8]}",
    )
    response = {
        "result": body,
        **body,
        "node_ids": sorted(network.graph.nodes),
        "provenance": _aggregate_provenance(network),
        "limitations": limitations,
        "parameters": {**network.parameters, **body.get("parameters", {})},
        "sources": sources,
        "analysis_id": analysis_id,
        "incomplete": bool(limitations)
        or any(not item.get("available", True) for item in sources),
        "elapsed_ms": round((time.perf_counter() - started) * 1000, 3),
        "svg": render_network_svg(svg_payload),
    }
    if analysis_id in _analyses:
        _analyses[analysis_id]["network"] = response
    return response


@router.get("/status")
def source_status():
    with _source_adapters() as adapters:
        statuses = _statuses(adapters)
    return {
        "sources": _status_payload(statuses),
        "incomplete": _incomplete(statuses, []),
    }


@router.get("/labels")
def labels(lang: str = Depends(get_lang)):
    return {key: get_text(key, lang) for key in _LABEL_KEYS}


@router.get("/identify")
def identify_compound(
    q: str = Query(..., min_length=1, description="SMILES or compound name"),
):
    with _source_adapters() as adapters:
        statuses = _statuses(adapters)
        limitations: list[str] = []
        try:
            compound = identify(q, adapters)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:  # partial source failure must not abort
            from .models import IdentifiedCompound

            compound = IdentifiedCompound(query=q, query_kind="unknown")
            limitations.append(f"identification incomplete: {exc}")
        limitations.extend(compound.limitations)
        return {
            "compound": compound.model_dump(mode="json"),
            "sources": _status_payload(statuses),
            "limitations": limitations,
            "incomplete": _incomplete(statuses, limitations),
        }


@router.get("/pathways")
def known_pathways(
    q: str = Query(..., min_length=1, description="SMILES or compound name"),
    max_pathways: int = Query(6, ge=1, le=12),
    max_modules: int = Query(6, ge=1, le=12),
    max_reactions: int = Query(6, ge=1, le=12),
):
    with _source_adapters() as adapters:
        statuses = _statuses(adapters)
        limitations: list[str] = []
        try:
            compound = identify(q, adapters)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:
            from .models import IdentifiedCompound

            compound = IdentifiedCompound(query=q, query_kind="unknown")
            limitations.append(f"identification incomplete: {exc}")
        limitations.extend(compound.limitations)

        pathways: list[Any] = []
        try:
            records, pathway_limitations = find_pathways(
                compound,
                adapters,
                max_pathways=max_pathways,
                max_modules=max_modules,
                max_reactions=max_reactions,
            )
            pathways = records
            limitations.extend(pathway_limitations)
            limitations.extend(_collect_limitations(pathways))
        except Exception as exc:
            limitations.append(f"pathway discovery incomplete: {exc}")
        limitations = _dedupe(limitations)
        rendered = render_pathways(pathways)
        payload = {
            "query": q,
            "compound": compound.model_dump(mode="json"),
            "pathways": rendered,
            "sources": _status_payload(statuses),
            "limitations": limitations,
            "incomplete": _incomplete(statuses, limitations),
        }
        limitation_items = _collect_limitation_items(pathways)
        payload["limitation_items"] = limitation_items
        payload["limitations"] = _dedupe([i["message"] for i in limitation_items] + limitations)
        payload["incomplete"] = _incomplete(statuses, payload["limitations"])
        analysis_id = _store_analysis(payload)
        return {**payload, "analysis_id": analysis_id}


@router.get("/analysis/{analysis_id}")
def analysis_snapshot(
    analysis_id: str,
    kind: Optional[str] = Query(None, description="compound or reaction"),
    id: Optional[str] = Query(None, min_length=1),
):
    """Read a stored analysis result instead of recomputing it."""

    snapshot = _analyses.get(analysis_id)
    if snapshot is None:
        raise HTTPException(status_code=404, detail="analysis snapshot not found")
    if kind is None:
        return snapshot
    if id is None:
        raise HTTPException(status_code=400, detail="id is required with kind")
    if kind not in ("compound", "reaction"):
        raise HTTPException(status_code=400, detail="unsupported detail kind")

    for pathway in snapshot["pathways"]:
        for reaction in pathway.get("reactions", []):
            if kind == "reaction" and reaction.get("id") == id:
                return {
                    "reaction": reaction,
                    "pathway_id": pathway.get("id"),
                    "sources": snapshot["sources"],
                    "limitations": snapshot["limitations"],
                }
            items = reaction.get("substrates", []) + reaction.get("products", [])
            for item in items:
                if kind == "compound" and item.get("compound_id") == id:
                    return {
                        "compound": {
                            **item,
                            "pathway_id": pathway.get("id"),
                            "pathway_name": pathway.get("name"),
                            "note": (
                                "Curated reference node from a stored analysis; "
                                "not proof of flux in a particular organism."
                            ),
                        },
                        "sources": snapshot["sources"],
                        "limitations": snapshot["limitations"],
                    }
    raise HTTPException(
        status_code=404, detail=f"{kind} {id} not found in analysis snapshot"
    )


@router.get("/balance/{reaction_id}")
def balance_endpoint(reaction_id: str):
    """Locally verify one curated reaction's stoichiometry."""

    with _source_adapters() as adapters:
        report = balance_reaction(reaction_id, adapters)
        return {
            **report.model_dump(mode="json"),
            "sources": _status_payload(_statuses(adapters)),
        }


@router.get("/network/stats")
def network_stats_endpoint(
    q: str = Query(..., min_length=1, description="SMILES or compound name"),
    analysis_id: Optional[str] = Query(None, description="Reuse a stored analysis"),
    direction_mode: DirectionMode = Query(DirectionMode.REVERSIBLE),
    max_reactions: int = Query(80, ge=1, le=200),
    verify_balance: bool = Query(True),
):
    """Local topology, data-quality and Stage 3.1 balance census."""

    started = time.perf_counter()
    with _source_adapters() as adapters:
        network, limitations, sources, source_id = _get_network(
            q, analysis_id, adapters, direction_mode, max_reactions, verify_balance
        )
        stats = network_stats(network)
        gaps = analyze_gaps(network)
        payload = {
            **stats.model_dump(mode="json"),
            "gaps": gaps.model_dump(mode="json"),
            "parameters": {
                **network.parameters,
                "query": q,
                "analysis_id": analysis_id,
            },
        }
        cycles = [item.model_dump(mode="json") for item in find_cycles(network)[0]]
        dead = find_dead_ends(network).model_dump(mode="json")
    return _network_response(
        network,
        limitations,
        sources,
        source_id,
        payload,
        started,
        cycles=cycles,
        dead_ends=dead,
    )


@router.get("/network/components")
def network_components_endpoint(
    q: str = Query(..., min_length=1),
    analysis_id: Optional[str] = Query(None),
    direction_mode: DirectionMode = Query(DirectionMode.REVERSIBLE),
    max_reactions: int = Query(80, ge=1, le=200),
    verify_balance: bool = Query(True),
):
    started = time.perf_counter()
    with _source_adapters() as adapters:
        network, limitations, sources, source_id = _get_network(
            q, analysis_id, adapters, direction_mode, max_reactions, verify_balance
        )
        payload = components_report(network)
    return _network_response(
        network, limitations, sources, source_id, payload, started
    )


@router.get("/network/cycles")
def network_cycles_endpoint(
    q: str = Query(..., min_length=1),
    analysis_id: Optional[str] = Query(None),
    direction_mode: DirectionMode = Query(DirectionMode.REVERSIBLE),
    max_reactions: int = Query(80, ge=1, le=200),
    verify_balance: bool = Query(True),
):
    started = time.perf_counter()
    with _source_adapters() as adapters:
        network, limitations, sources, source_id = _get_network(
            q, analysis_id, adapters, direction_mode, max_reactions, verify_balance
        )
        payload = cycles_report(network)
    return _network_response(
        network,
        limitations,
        sources,
        source_id,
        payload,
        started,
        cycles=payload["with_currency"],
    )


@router.get("/network/dead-ends")
def network_dead_ends_endpoint(
    q: str = Query(..., min_length=1),
    analysis_id: Optional[str] = Query(None),
    direction_mode: DirectionMode = Query(DirectionMode.REVERSIBLE),
    max_reactions: int = Query(80, ge=1, le=200),
    verify_balance: bool = Query(True),
):
    started = time.perf_counter()
    with _source_adapters() as adapters:
        network, limitations, sources, source_id = _get_network(
            q, analysis_id, adapters, direction_mode, max_reactions, verify_balance
        )
        payload = dead_ends_report(network)
    return _network_response(
        network,
        limitations,
        sources,
        source_id,
        payload,
        started,
        dead_ends=payload["with_currency"],
    )


@router.get("/network/routes")
def network_routes_endpoint(
    q: str = Query(..., min_length=1),
    source: str = Query(..., min_length=1, description="Source metabolite ID"),
    target: str = Query(..., min_length=1, description="Target metabolite ID"),
    max_length: int = Query(6, ge=1, le=12),
    max_routes: int = Query(10, ge=1, le=50),
    direction_mode: DirectionMode = Query(DirectionMode.REVERSIBLE),
    exclude_currency_metabolites: bool = Query(False),
    search_mode: Literal["routes", "shortest", "alternative"] = Query("routes"),
    max_expansions: int = Query(20000, ge=1, le=200000),
    analysis_id: Optional[str] = Query(None),
    max_reactions: int = Query(80, ge=1, le=200),
    verify_balance: bool = Query(True),
):
    """Bounded route search over locally built, curated reaction graphs."""

    started = time.perf_counter()
    with _source_adapters() as adapters:
        network, limitations, sources, source_id = _get_network(
            q, analysis_id, adapters, direction_mode, max_reactions, verify_balance
        )
        if search_mode == "shortest":
            result = find_shortest_routes(
                network,
                source,
                target,
                max_length=max_length,
                max_routes=max_routes,
                exclude_currency=exclude_currency_metabolites,
                max_expansions=max_expansions,
            )
        elif search_mode == "alternative":
            result = find_alternative_routes(
                network,
                source,
                target,
                max_length=max_length,
                max_routes=max_routes,
                exclude_currency=exclude_currency_metabolites,
                max_expansions=max_expansions,
            )
        else:
            result = find_routes(
                network,
                source,
                target,
                max_length=max_length,
                max_routes=max_routes,
                exclude_currency=exclude_currency_metabolites,
                max_expansions=max_expansions,
            )
        payload = result.model_dump(mode="json")
        payload["parameters"].update({"query": q, "analysis_id": analysis_id})
    return _network_response(
        network, limitations, sources, source_id, payload, started
    )


def _compound_from_snapshot(snapshot: Dict[str, Any], compound_id: str) -> Optional[Dict[str, Any]]:
    pathways = [PathwayRecord.model_validate(p) for p in snapshot.get("pathways", [])]
    found = None
    appears: list[Dict[str, Any]] = []
    related_pathways: set[str] = set()
    for pathway in pathways:
        for reaction in pathway.reactions:
            for item in reaction.substrates + reaction.products:
                if item.compound_id == compound_id:
                    found = item
                    related_pathways.add(pathway.id)
                    appears.append({
                        "pathway_id": pathway.id,
                        "pathway_name": pathway.name,
                        "reaction_id": reaction.id,
                        "reaction_name": reaction.name,
                        "equation": reaction.equation,
                        "role": item.role.value if hasattr(item.role, "value") else str(item.role),
                        "coefficient": item.coefficient,
                        "direction": reaction.equation_direction.value if hasattr(reaction.equation_direction, "value") else str(reaction.equation_direction),
                    })
    if found is None:
        return None
    # enrich from identified compound hits if ids/names match
    ident = snapshot.get("compound") or {}
    hits = ident.get("hits") or []
    enrich_hit = None
    for h in hits:
        rid = str(h.get("record_id", ""))
        if rid.endswith(compound_id) or rid == compound_id or (found.name and h.get("name") and found.name.lower() in str(h.get("name")).lower()):
            enrich_hit = h
            break
    obj_limitations = []
    for a in appears:
        # reaction-specific limitations are attached to reaction cards; only metabolite-relevant here
        pass
    if not found.name:
        obj_limitations.append({"scope":"metabolite","object_type":"metabolite","object_id":compound_id,"source":str(found.source),"message":"Metabolite name not provided by source for this node."})
    if enrich_hit is None and not ident.get("canonical_smiles"):
        obj_limitations.append({"scope":"metabolite","object_type":"metabolite","object_id":compound_id,"source":"","message":"No detailed structure record linked in current analysis snapshot; chemical properties may be unavailable."})
    return {
        "compound": {
            **found.model_dump(mode="json"),
            "pathway_ids": sorted(related_pathways),
            "pathway_name": next((a["pathway_name"] for a in appears), ""),
            "appears_in_reactions": appears,
            "chemical": {
                "formula": (enrich_hit or {}).get("formula") or ident.get("formula"),
                "smiles": (enrich_hit or {}).get("smiles") or ident.get("canonical_smiles"),
                "inchikey": (enrich_hit or {}).get("inchikey") or ident.get("inchikey"),
                "molecular_weight": ident.get("molecular_weight"),
                "charge": None,
            },
            "identification": {
                "query": ident.get("query"),
                "query_kind": ident.get("query_kind"),
                "ambiguous": ident.get("ambiguous", False),
                "candidates": ident.get("candidates", []),
            },
            "source_links": [h for h in hits if str(h.get("record_id","")).endswith(compound_id) or h == enrich_hit],
            "note": "Curated reference node from analysis; not proof of flux in a particular organism.",
        },
        "sources": snapshot.get("sources", []),
        "limitations": [i["message"] for i in obj_limitations],
        "limitation_items": obj_limitations,
    }


@router.get("/compound")
def compound_details(
    q: str = Query(..., min_length=1),
    id: str = Query(..., min_length=1, description="Compound identifier"),
    analysis_id: Optional[str] = Query(None),
):
    """Return one curated compound node. Prefer analysis snapshot for context."""

    if analysis_id and analysis_id in _analyses:
        payload = _compound_from_snapshot(_analyses[analysis_id], id)
        if payload is not None:
            return payload
    with _source_adapters() as adapters:
        statuses = _statuses(adapters)
        try:
            compound = identify(q, adapters)
            records, pathway_limitations = find_pathways(
                compound, adapters, max_pathways=6, max_modules=6, max_reactions=8
            )
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=503, detail=f"sources unavailable: {exc}") from exc

        snapshot = {
            "compound": compound.model_dump(mode="json"),
            "pathways": [p.model_dump(mode="json") for p in records],
            "sources": _status_payload(statuses),
            "limitations": _dedupe(pathway_limitations + _collect_limitations(records)),
        }
        payload = _compound_from_snapshot(snapshot, id)
        if payload is not None:
            return payload
        raise HTTPException(status_code=404, detail=f"compound {id} not found in curated results")


def _reaction_from_snapshot(snapshot: Dict[str, Any], reaction_id: str) -> Optional[Dict[str, Any]]:
    pathways = [PathwayRecord.model_validate(p) for p in snapshot.get("pathways", [])]
    for pathway in pathways:
        for reaction in pathway.reactions:
            if reaction.id != reaction_id:
                continue
            rx = reaction.model_dump(mode="json")
            rx["pathway_id"] = pathway.id
            rx["pathway_name"] = pathway.name
            rx["provenance"] = [_provenance_view(p) for p in (reaction.provenance or [])]
            rx["physiological_claims"] = [_claim_view(c) for c in (getattr(reaction, "physiological_claims", None) or [])]
            for enz in rx.get("enzymes", []):
                enz["status_explanation"] = "UniProt protein record; catalytic claim status is shown per claim."
                for claim in enz.get("catalytic_claims", []) or []:
                    claim["status_explanation"] = _status_explanation(claim.get("status"))
                    claim["provenance"] = [_provenance_view(p) for p in (claim.get("provenance") or [])]
            lim_items = []
            for lim in (reaction.limitations or []):
                lim_items.append({"scope":"reaction","object_type":"reaction","object_id":reaction.id,"source":str(getattr(reaction.source, "value", reaction.source)),"message":lim})
            return {
                "reaction": rx,
                "sources": snapshot.get("sources", []),
                "limitations": [i["message"] for i in lim_items],
                "limitation_items": lim_items,
            }
    return None


@router.get("/reaction")
def reaction_details(
    q: str = Query(..., min_length=1),
    id: str = Query(..., min_length=1, description="Reaction identifier"),
    analysis_id: Optional[str] = Query(None),
):
    """Return one curated reaction. Prefer analysis snapshot for context."""

    if analysis_id and analysis_id in _analyses:
        payload = _reaction_from_snapshot(_analyses[analysis_id], id)
        if payload is not None:
            return payload
    with _source_adapters() as adapters:
        try:
            compound = identify(q, adapters)
            records, pathway_limitations = find_pathways(
                compound, adapters, max_pathways=6, max_modules=6, max_reactions=8
            )
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=503, detail=f"sources unavailable: {exc}") from exc
        snapshot = {
            "pathways": [p.model_dump(mode="json") for p in records],
            "sources": _status_payload(_statuses(adapters)),
            "limitations": _dedupe(pathway_limitations + _collect_limitations(records)),
        }
        payload = _reaction_from_snapshot(snapshot, id)
        if payload is not None:
            return payload
        raise HTTPException(status_code=404, detail=f"reaction {id} not found in curated results")


# ---- Stage 3.3 organism-specific network endpoints (additive) ----


@router.get("/organisms")
def list_organisms(q: Optional[str] = Query(None, description="Search organism name/code")):
    with _source_adapters() as adapters:
        items = _organism_service.list_organisms(adapters, query=q)
        limitations = list(getattr(_organism_service, "_last_list_limitations", []) or [])
        # remove fabricated unknowns if any old cache/service returns them
        items = [i for i in items if i.get("organism_id") != "unknown"]
        if not items and not limitations:
            limitations = ["No organisms found. KEGG listing may be unavailable; try a specific organism code like hsa/mmu/sce/eco."]
        return {
            "organisms": items,
            "sources": _status_payload(_statuses(adapters)),
            "limitations": limitations,
            "incomplete": bool(limitations),
        }


@router.get("/organisms/{organism_id}")
def get_organism(organism_id: str):
    with _source_adapters() as adapters:
        org = _organism_service.get_organism(organism_id, adapters)
        if org is None:
            raise HTTPException(status_code=404, detail="organism not found")
        build = _organism_store.get_active_build(organism_id)
        return {
            "organism": org,
            "active_build": build,
            "sources": _status_payload(_statuses(adapters)),
        }


@router.post("/organisms/{organism_id}/build")
def build_organism_network(
    organism_id: str,
    max_pathways: int = Query(30, ge=1, le=200),
    max_genes_per_pathway: int = Query(200, ge=1, le=1000),
    max_reactions: int = Query(1000, ge=1, le=5000),
):
    with _source_adapters() as adapters:
        try:
            build = _organism_service.build(
                organism_id,
                adapters,
                max_pathways=max_pathways,
                max_genes_per_pathway=max_genes_per_pathway,
                max_reactions=max_reactions,
            )
        except KeyError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=503, detail=f"organism build failed: {exc}") from exc
        return {"organism_id": organism_id, "build": build, "sources": _status_payload(_statuses(adapters))}


@router.get("/organisms/{organism_id}/network")
def organism_network(
    organism_id: str,
    evidence_level: Optional[str] = Query(None),
    source: Optional[str] = Query(None),
    direction: Optional[str] = Query(None),
    balance_status: Optional[str] = Query(None),
    enzyme_annotation: Optional[str] = Query(None),
    limit: int = Query(500, ge=1, le=5000),
):
    with _source_adapters() as adapters:
        payload = _organism_service.get_network(
            organism_id,
            adapters,
            evidence_status=evidence_level,
            source=source,
            direction=direction,
            balance_status=balance_status,
            enzyme=enzyme_annotation,
            limit=limit,
        )
        payload["sources"] = _status_payload(_statuses(adapters))
        payload["incomplete"] = bool(payload.get("limitations"))
        return payload


@router.get("/organisms/{organism_id}/reactions")
def organism_reactions(
    organism_id: str,
    evidence_level: Optional[str] = Query(None),
    source: Optional[str] = Query(None),
    direction: Optional[str] = Query(None),
    balance_status: Optional[str] = Query(None),
    enzyme_annotation: Optional[str] = Query(None),
    limit: int = Query(500, ge=1, le=5000),
):
    return organism_network(
        organism_id,
        evidence_level=evidence_level,
        source=source,
        direction=direction,
        balance_status=balance_status,
        enzyme_annotation=enzyme_annotation,
        limit=limit,
    )


@router.get("/organisms/{organism_id}/quality")
def organism_quality(organism_id: str):
    payload = _organism_service.quality(organism_id)
    with _source_adapters() as adapters:
        payload["sources"] = _status_payload(_statuses(adapters))
    payload["incomplete"] = bool(payload.get("limitations"))
    return payload


@router.get("/organisms/{organism_id}/export")
def organism_export(organism_id: str):
    payload = _organism_service.export(organism_id)
    with _source_adapters() as adapters:
        payload["sources"] = _status_payload(_statuses(adapters))
    payload["incomplete"] = bool(payload.get("limitations"))
    return payload


# ---- Stage 4.0 FBA endpoints (additive, explicit user action only) ----


@router.post("/fba/model")
def fba_model(request: Dict[str, Any]):
    try:
        req = FBARequest.model_validate(request)
        model = _fba_service.build_model(req)
        payload = {"model": model.model_dump(mode="json"), "incomplete": bool(model.limitations)}
        payload["result_id"] = _fba_service._store_result("model", req, payload)
        return payload
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/fba/matrix")
def fba_matrix(request: Dict[str, Any]):
    try:
        req = FBARequest.model_validate(request)
        payload = _fba_service.matrix(req)
        payload["incomplete"] = bool(payload.get("model", {}).get("limitations"))
        return payload
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/fba/validate")
def fba_validate(request: Dict[str, Any]):
    try:
        req = FBARequest.model_validate(request)
        result = _fba_service.validate(req)
        result_id = next((l.split(":",1)[1] for l in result.limitations if l.startswith("result_id:")), None)
        return {"validation": result.model_dump(mode="json"), "result_id": result_id, "incomplete": bool(result.limitations)}
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/fba/run")
def fba_run(request: Dict[str, Any]):
    try:
        req = FBARequest.model_validate(request)
        result = _fba_service.run(req)
        result_id = next((l.split(":",1)[1] for l in result.limitations if l.startswith("result_id:")), None)
        return {"result": result.model_dump(mode="json"), "result_id": result_id, "incomplete": result.status.value != "OPTIMAL" or bool(result.limitations)}
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/fba/fva")
def fba_fva(request: Dict[str, Any]):
    try:
        req = FBARequest.model_validate(request)
        result = _fba_service.fva(req)
        result_id = next((l.split(":",1)[1] for l in result.limitations if l.startswith("result_id:")), None)
        return {"result": result.model_dump(mode="json"), "result_id": result_id, "incomplete": result.status.value != "OPTIMAL" or bool(result.limitations)}
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.get("/fba/results/{result_id}")
def fba_result_get(result_id: str):
    payload = _fba_service.get_result(result_id)
    if payload is None:
        raise HTTPException(status_code=404, detail="FBA result not found")
    return payload
