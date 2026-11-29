"""ChEBI adapter: chemical entities and their ontology classification.

ChEBI does not curate metabolic pathways or protein sequences.
"""
from __future__ import annotations

import re
from typing import Any, Dict, Optional

from ..models import (
    Provenance,
    SOURCE_CAPABILITIES,
    SourceName,
)
from .base import CacheResult, SourceAdapter


class ChEBIAdapter(SourceAdapter):
    name = SourceName.CHEBI
    base_url = "https://www.ebi.ac.uk/chebi/backend/api/public"
    capabilities = SOURCE_CAPABILITIES[SourceName.CHEBI]
    default_ttl = 86400

    def _provenance(
        self, record_id: str, field: str, claim: str, cache: CacheResult
    ) -> Provenance:
        return Provenance(
            source=self.name,
            record_id=record_id,
            url=f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={record_id}",
            field=field,
            claim=claim,
            method="ChEBI public REST JSON parsing",
            retrieved_at=cache.retrieved_at,
            limitations=(["served from stale cache"] if cache.stale else []),
        )

    def get_compound(self, chebi_id: str) -> Dict[str, Any]:
        identifier = chebi_id if chebi_id.upper().startswith("CHEBI:") else "CHEBI:" + chebi_id
        numeric = re.sub(r"\D", "", identifier)
        cache = self.get_json(f"/compound/{numeric}/")
        entry = cache.data
        accession = entry.get("chebi_accession", identifier)
        chemical = entry.get("chemical_data") or {}
        roles = entry.get("roles_classification") or {}
        ontology = entry.get("ontology_relations") or {}
        return {
            "id": accession,
            "name": entry.get("name", ""),
            "definition": entry.get("definition"),
            "formula": chemical.get("formula"),
            "mass": chemical.get("mass"),
            "charge": chemical.get("charge"),
            "roles": roles,
            "ontology": ontology,
            "url": f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={accession}",
            "provenance": [
                self._provenance(
                    accession,
                    "chebi_accession/chemical_data",
                    f"{accession}: {entry.get('name', '')}",
                    cache,
                ),
                self._provenance(
                    accession,
                    "roles_classification/ontology_relations",
                    "ChEBI classification of the chemical entity",
                    cache,
                ),
            ],
            "_retrieved_at": cache.retrieved_at,
            "_stale": cache.stale,
        }
