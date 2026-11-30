"""UniProt REST adapter: proteins and enzymes only.

UniProt catalytic-activity evidence (ECO codes) is attached to the concrete
claim it supports.  It is never propagated to an entire pathway.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

from ..models import (
    EnzymaticClaim,
    EnzymeRecord,
    EvidenceStatus,
    PhysiologicalDirection,
    Provenance,
    SOURCE_CAPABILITIES,
    SourceName,
)
from .base import CacheResult, SourceAdapter

_EXPERIMENTAL_ECO = {"ECO:0000269"}


class UniProtAdapter(SourceAdapter):
    name = SourceName.UNIPROT
    base_url = "https://rest.uniprot.org"
    capabilities = SOURCE_CAPABILITIES[SourceName.UNIPROT]
    default_ttl = 86400

    def _provenance(
        self,
        accession: str,
        field: str,
        claim: str,
        cache: CacheResult,
        eco_codes: Optional[List[str]] = None,
        raw: Optional[str] = None,
        limitations: Optional[List[str]] = None,
    ) -> Provenance:
        return Provenance(
            source=self.name,
            record_id=accession,
            url=f"https://www.uniprot.org/uniprotkb/{accession}/entry",
            field=field,
            claim=claim,
            method="UniProt REST JSON parsing",
            retrieved_at=cache.retrieved_at,
            eco_codes=eco_codes or [],
            raw_excerpt=raw[:500] if raw else None,
            limitations=(limitations or []) + (
                ["served from stale cache"] if cache.stale else []
            ),
        )

    @staticmethod
    def _meta(data: Dict[str, Any], cache: CacheResult) -> Dict[str, Any]:
        data["_retrieved_at"] = cache.retrieved_at
        data["_stale"] = cache.stale
        return data

    @staticmethod
    def _eco_codes(evidence: List[Dict[str, Any]]) -> List[str]:
        return [
            item.get("evidenceCode", "")
            for item in evidence
            if item.get("evidenceCode")
        ]

    @staticmethod
    def _status_for(
        eco_codes: List[str], reviewed: bool = False
    ) -> EvidenceStatus:
        """Evidence level of one claim; reviewed entry status is not evidence."""

        del reviewed  # entry-level status is stored separately on EnzymeRecord
        if _EXPERIMENTAL_ECO.intersection(eco_codes):
            return EvidenceStatus.EXPERIMENTALLY_CONFIRMED
        if eco_codes:
            return EvidenceStatus.DATABASE_CURATED
        return EvidenceStatus.UNKNOWN

    def get(self, accession: str) -> Dict[str, Any]:
        cache = self.get_json("/uniprotkb/" + accession)
        entry = cache.data
        reviewed = "reviewed" in entry.get("entryType", "").lower()
        claims: List[EnzymaticClaim] = []
        for comment in entry.get("comments", []):
            if comment.get("commentType") != "CATALYTIC ACTIVITY":
                continue
            reaction = comment.get("reaction") or {}
            equation = reaction.get("name", "")
            ec = reaction.get("ecNumber", "")
            reaction_eco = self._eco_codes(reaction.get("evidences", []))
            directions = comment.get("physiologicalReactions") or []
            # Specific LR/RL/BI variants from physiologicalReactions are the
            # most informative; keep them before the master reaction.
            rhea_ids = []
            for direction in directions:
                cross = direction.get("reactionCrossReference") or {}
                if cross.get("database") == "Rhea" and cross.get("id"):
                    rhea_ids.append(cross["id"])
            for cross in reaction.get("reactionCrossReferences", []):
                if cross.get("database") == "Rhea" and cross.get("id"):
                    rhea_ids.append(cross["id"])
            rhea_ids = list(dict.fromkeys(rhea_ids))
            claim_specs = []
            if directions:
                for direction in directions:
                    dtype = direction.get("directionType", "")
                    claim_specs.append(
                        (
                            PhysiologicalDirection.LEFT_TO_RIGHT
                            if dtype == "left-to-right"
                            else PhysiologicalDirection.RIGHT_TO_LEFT
                            if dtype == "right-to-left"
                            else PhysiologicalDirection.UNKNOWN,
                            self._eco_codes(direction.get("evidences", [])),
                            f"physiologicalReactions:{dtype}",
                        )
                    )
            else:
                claim_specs.append((PhysiologicalDirection.UNKNOWN, reaction_eco, "reaction"))
            for direction, eco_codes, field in claim_specs:
                claim_text = (
                    f"EC {ec}: {equation} "
                    f"(physiological direction: {direction.value})"
                )
                claim_limitations = [
                    "evidence applies to this protein/reaction claim only, "
                    "not to a whole pathway"
                ]
                if not eco_codes:
                    claim_limitations.append(
                        "no claim-level evidence code; reviewed UniProt entry "
                        "does not raise the evidence level of this assertion"
                    )
                claims.append(
                    EnzymaticClaim(
                        ec_number=ec,
                        reaction_equation=equation,
                        physiological_direction=direction,
                        status=self._status_for(eco_codes, reviewed),
                        rhea_ids=rhea_ids,
                        provenance=[
                            self._provenance(
                                accession,
                                f"comments:CATALYTIC_ACTIVITY/{field}",
                                claim_text,
                                cache,
                                eco_codes=eco_codes,
                                raw=equation,
                                limitations=claim_limitations,
                            )
                        ],
                    )
                )

        record = EnzymeRecord(
            accession=entry.get("primaryAccession", accession),
            name=(
                (entry.get("proteinDescription", {})
                     .get("recommendedName", {})
                     .get("fullName", {})
                     .get("value"))
                or entry.get("uniProtkbId", accession)
            ),
            organism=entry.get("organism", {}).get("scientificName", ""),
            ec_numbers=sorted({claim.ec_number for claim in claims if claim.ec_number}),
            sequence_length=entry.get("sequence", {}).get("length"),
            url=f"https://www.uniprot.org/uniprotkb/{accession}/entry",
            reviewed=reviewed,
            catalytic_claims=claims,
            limitations=[
                "no Biopython sequence analysis in stage 2; length only"
            ],
        )
        return self._meta(
            {
                **record.model_dump(mode="json"),
                "provenance": [
                    self._provenance(
                        accession,
                        "primaryAccession/organism",
                        f"{record.name} ({record.organism})",
                        cache,
                        limitations=[
                            "reviewed status describes the UniProt entry, not "
                            "each catalytic claim"
                        ],
                    )
                ],
            },
            cache,
        )

    def search_by_ec(
        self,
        ec_number: str,
        limit: int = 3,
        *,
        taxonomy_id: Optional[int] = None,
        organism_id: Optional[str] = None,
        reviewed_only: bool = True,
    ) -> List[Dict[str, Any]]:
        query_parts = [f"ec:{ec_number}"]
        if reviewed_only:
            query_parts.append("reviewed:true")
        if taxonomy_id is not None:
            query_parts.append(f"organism_id:{int(taxonomy_id)}")
        elif organism_id:
            # organism_id can be passed as taxon id string in Stage 3.3.
            query_parts.append(f"organism_id:{organism_id}")
        cache = self.get_json(
            "/uniprotkb/search",
            {
                "query": " AND ".join(query_parts),
                "fields": "accession,id,protein_name,organism_name,organism_id,reviewed,ec",
                "format": "json",
                "size": min(max(limit, 1), 25),
            },
        )
        hits = []
        for entry in cache.data.get("results", []):
            accession = entry.get("primaryAccession", "")
            organism = entry.get("organism", {}) or {}
            hits.append(
                self._meta(
                    {
                        "accession": accession,
                        "name": entry.get("uniProtkbId", accession),
                        "organism": organism.get("scientificName", ""),
                        "taxonomy_id": organism.get("taxonId"),
                        "reviewed": "reviewed" in str(entry.get("entryType", "")).lower(),
                        "url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
                        "provenance": self._provenance(
                            accession,
                            "search:ec",
                            f"EC {ec_number} -> {accession} ({organism.get('scientificName', '')})",
                            cache,
                            limitations=[
                                "EC search hit is protein evidence; reaction identity and organism presence require explicit mapping"
                            ],
                        ),
                    },
                    cache,
                )
            )
        return hits
