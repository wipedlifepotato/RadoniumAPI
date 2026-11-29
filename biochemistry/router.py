"""Additive API for known biochemical pathways.

Source failures are degraded, not fatal: a response always reports which
sources were available, what was retrieved and why the result is incomplete.
"""
from __future__ import annotations

from contextlib import contextmanager
from typing import Any, Dict, Iterator, Optional

from fastapi import APIRouter, Depends, HTTPException, Query

from i18n import get_lang, get_text

from .databases import ADAPTERS
from .models import SourceStatus
from .pathways import find_pathways
from .structures import identify
from .visualization import render_pathways

router = APIRouter(prefix="/api/biochemistry", tags=["biochemistry"])

_adapter_override: Optional[Dict[str, Any]] = None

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
    items: list[str] = []
    for pathway in pathways:
        items.extend(pathway.limitations)
        for reaction in pathway.reactions:
            items.extend(reaction.limitations)
        for enzyme in (item for reaction in pathway.reactions for item in reaction.enzymes):
            items.extend(enzyme.limitations)
    return _dedupe(items)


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

        return {
            "query": q,
            "compound": compound.model_dump(mode="json"),
            "pathways": render_pathways(pathways),
            "sources": _status_payload(statuses),
            "limitations": limitations,
            "incomplete": _incomplete(statuses, limitations),
        }


@router.get("/compound")
def compound_details(
    q: str = Query(..., min_length=1),
    id: str = Query(..., min_length=1, description="Compound identifier"),
):
    """Return one curated compound node from the result for this query."""

    with _source_adapters() as adapters:
        statuses = _statuses(adapters)
        limitations: list[str] = []
        try:
            compound = identify(q, adapters)
            records, pathway_limitations = find_pathways(
                compound, adapters, max_pathways=6, max_modules=6, max_reactions=8
            )
            limitations.extend(pathway_limitations)
            limitations.extend(_collect_limitations(records))
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=503, detail=f"sources unavailable: {exc}") from exc

        for pathway in records:
            for reaction in pathway.reactions:
                for item in reaction.substrates + reaction.products:
                    if item.compound_id == id:
                        return {
                            "compound": {
                                **item.model_dump(mode="json"),
                                "pathway_id": pathway.id,
                                "pathway_name": pathway.name,
                                "note": (
                                    "Curated reference node; not proof of flux "
                                    "in a particular organism."
                                ),
                            },
                            "sources": _status_payload(statuses),
                            "limitations": _dedupe(limitations),
                        }
        raise HTTPException(
            status_code=404, detail=f"compound {id} not found in curated results"
        )


@router.get("/reaction")
def reaction_details(
    q: str = Query(..., min_length=1),
    id: str = Query(..., min_length=1, description="Reaction identifier"),
):
    """Return one curated reaction from the result for this compound."""

    with _source_adapters() as adapters:
        limitations: list[str] = []
        try:
            compound = identify(q, adapters)
            records, pathway_limitations = find_pathways(
                compound, adapters, max_pathways=6, max_modules=6, max_reactions=8
            )
            limitations.extend(pathway_limitations)
            limitations.extend(_collect_limitations(records))
            limitations = _dedupe(limitations)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
        except Exception as exc:
            raise HTTPException(status_code=503, detail=f"sources unavailable: {exc}") from exc

        for pathway in records:
            for reaction in pathway.reactions:
                if reaction.id == id:
                    return {
                        "reaction": reaction.model_dump(mode="json"),
                        "pathway_id": pathway.id,
                        "sources": _status_payload(_statuses(adapters)),
                        "limitations": limitations,
                    }
        raise HTTPException(
            status_code=404, detail=f"reaction {id} not found in curated results"
        )
