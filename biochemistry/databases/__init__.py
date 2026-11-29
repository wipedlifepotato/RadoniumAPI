"""External source adapters.

Each adapter declares what it can actually curate; capabilities are checked
before a module asks an adapter for data.
"""

from ..models import SourceStatus
from .base import (
    CacheResult,
    SourceAdapter,
    SourceUnavailable,
    set_session_factory,
)
from .chebi import ChEBIAdapter
from .kegg import KEGGAdapter
from .rhea import RheaAdapter
from .uniprot import UniProtAdapter

ADAPTERS = {
    "KEGG": KEGGAdapter,
    "Rhea": RheaAdapter,
    "UniProt": UniProtAdapter,
    "ChEBI": ChEBIAdapter,
}


def sources_status() -> list[SourceStatus]:
    """Report configured sources without making network requests."""

    return [adapter_class().status() for adapter_class in ADAPTERS.values()]


__all__ = [
    "ADAPTERS",
    "CacheResult",
    "ChEBIAdapter",
    "KEGGAdapter",
    "RheaAdapter",
    "SourceAdapter",
    "SourceUnavailable",
    "UniProtAdapter",
    "set_session_factory",
    "sources_status",
]
