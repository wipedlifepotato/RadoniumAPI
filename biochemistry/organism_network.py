"""Stage 3.3 organism-specific metabolic network build and query service.

Conservative rules:
- KEGG reference maps are not organism presence proof.
- EC equality is not reaction identity proof.
- Organism association is derived from explicit evidence records; statuses are not exclusive.
- No reaction prediction, no flux bounds, no FBA.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
import re
from typing import Any, Dict, Iterable, List, Optional, Tuple
from uuid import uuid4

from .balance import balance_reaction
from .databases import SourceUnavailable
from .models import (
    CobraReadyMetabolite,
    CobraReadyModel,
    CobraReadyReaction,
    EvidenceClaim,
    EvidenceStatus,
    Organism,
    OrganismBuildStatus,
    OrganismEvidence,
    OrganismNetworkBuild,
    OrganismNetworkQuality,
    OrganismProteinLink,
    OrganismReaction,
    OrganismReactionAssociationStatus,
    ParticipantRole,
    Provenance,
    SourceName,
)
from .organism_store import OrganismStore
from .reactions import parse_equation_detailed
from .organism_store import _dump, _load


def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _prov_list(items: Iterable[Any]) -> List[Dict[str, Any]]:
    out = []
    for item in items or []:
        if hasattr(item, "model_dump"):
            out.append(item.model_dump(mode="json"))
        elif isinstance(item, dict):
            out.append(item)
    return out


def _dedupe_str(values: Iterable[Any]) -> List[str]:
    seen = set()
    out = []
    for v in values or []:
        s = str(v).strip()
        if not s or s in seen:
            continue
        seen.add(s)
        out.append(s)
    return out


def _status_rank(status: str) -> int:
    order = {
        OrganismReactionAssociationStatus.DIRECT_ORGANISM_ANNOTATION.value: 5,
        OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value: 4,
        OrganismReactionAssociationStatus.INFERRED_ASSOCIATION.value: 3,
        OrganismReactionAssociationStatus.REFERENCE_ONLY.value: 2,
        OrganismReactionAssociationStatus.UNKNOWN.value: 1,
    }
    return order.get(status, 0)


def derive_association_status(evidence: List[Dict[str, Any]]) -> str:
    statuses = {str(e.get("status")) for e in evidence}
    if OrganismReactionAssociationStatus.DIRECT_ORGANISM_ANNOTATION.value in statuses:
        return OrganismReactionAssociationStatus.DIRECT_ORGANISM_ANNOTATION.value
    if OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value in statuses:
        return OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value
    if OrganismReactionAssociationStatus.INFERRED_ASSOCIATION.value in statuses:
        return OrganismReactionAssociationStatus.INFERRED_ASSOCIATION.value
    if OrganismReactionAssociationStatus.REFERENCE_ONLY.value in statuses:
        return OrganismReactionAssociationStatus.REFERENCE_ONLY.value
    return OrganismReactionAssociationStatus.UNKNOWN.value


def _normalize_role(compound_id: str, default_side: str) -> str:
    # Never infer by name only; no curated role evidence in this build pipeline yet.
    return ParticipantRole.UNKNOWN.value


@dataclass
class BuildContext:
    organism: Dict[str, Any]
    adapters: Dict[str, Any]
    store: OrganismStore
    build_id: str
    limitations: List[str]


_BUILTIN_ORGANISMS = [
    {"organism_id":"hsa","scientific_name":"Homo sapiens (human)","taxonomy_id":9606,"kegg_organism_code":"hsa","kegg_t_number":"T01001","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T01001"},
    {"organism_id":"mmu","scientific_name":"Mus musculus (mouse)","taxonomy_id":10090,"kegg_organism_code":"mmu","kegg_t_number":"T01002","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T01002"},
    {"organism_id":"rno","scientific_name":"Rattus norvegicus (rat)","taxonomy_id":10116,"kegg_organism_code":"rno","kegg_t_number":"T01003","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T01003"},
    {"organism_id":"sce","scientific_name":"Saccharomyces cerevisiae (budding yeast)","taxonomy_id":559292,"kegg_organism_code":"sce","kegg_t_number":"T00005","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T00005"},
    {"organism_id":"eco","scientific_name":"Escherichia coli K-12 MG1655","taxonomy_id":511145,"kegg_organism_code":"eco","kegg_t_number":"T00007","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T00007"},
    {"organism_id":"dme","scientific_name":"Drosophila melanogaster (fruit fly)","taxonomy_id":7227,"kegg_organism_code":"dme","kegg_t_number":"T01005","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T01005"},
    {"organism_id":"ath","scientific_name":"Arabidopsis thaliana (thale cress)","taxonomy_id":3702,"kegg_organism_code":"ath","kegg_t_number":"T00041","source":"KEGG","url":"https://www.kegg.jp/entry/gn:T00041"},
]


class OrganismNetworkService:
    def __init__(self, store: OrganismStore):
        self.store = store
        self._last_list_limitations: List[str] = []

    # ---- organism registry ----

    def _builtin_organisms(self, query: Optional[str] = None) -> List[Dict[str, Any]]:
        items = []
        q = (query or "").strip().lower()
        for item in _BUILTIN_ORGANISMS:
            org = dict(item)
            org.setdefault("provenance", [])
            org.setdefault("limitations", ["Built-in minimal organism registry fallback; KEGG live listing unavailable in this environment."])
            if not q or q in org["organism_id"].lower() or q in org["scientific_name"].lower() or q in str(org.get("kegg_organism_code","" )).lower():
                items.append(org)
        return items

    def list_organisms(self, adapters: Dict[str, Any], query: Optional[str] = None) -> List[Dict[str, Any]]:
        self._last_list_limitations = []
        # Prefer local registry; optionally enrich from KEGG list.
        local = self.store.list_organisms(limit=500, query=query)
        if local:
            return local
        kegg = adapters.get("KEGG")
        organisms = None
        if kegg is not None:
            try:
                organisms = kegg.find_organism(query) if query else kegg.list_organisms()
            except Exception as exc:
                self._last_list_limitations = [f"KEGG organism listing unavailable: {exc}"]
                organisms = None
        if organisms is None:
            fallback = self._builtin_organisms(query)
            if fallback:
                for org in fallback:
                    self.store.upsert_organism(org)
                return fallback
            return []
        result = []
        for item in organisms[:200]:
            org = self._organism_from_kegg(item)
            self.store.upsert_organism(org)
            result.append(org)
        if query:
            q = query.lower()
            result = [o for o in result if q in o["organism_id"].lower() or q in o.get("scientific_name", "").lower() or q in str(o.get("kegg_organism_code", "")).lower()]
        return result

    def get_organism(self, organism_id: str, adapters: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        org = self.store.get_organism(organism_id)
        if org:
            return org
        kegg = adapters.get("KEGG")
        if kegg is not None:
            # Try targeted lookup first (works when /list/organism returns 400).
            try:
                if hasattr(kegg, "get_organism_info") and re.fullmatch(r"[a-z]{3,4}", organism_id.strip().lower()):
                    info = kegg.get_organism_info(organism_id.strip().lower())
                    if info:
                        org = self._organism_from_kegg(info)
                        self.store.upsert_organism(org)
                        return org
            except Exception:
                pass
            try:
                matches = kegg.find_organism(organism_id)
            except Exception:
                matches = []
            for item in matches:
                org = self._organism_from_kegg(item)
                self.store.upsert_organism(org)
                if org["organism_id"] == organism_id or org.get("kegg_organism_code") == organism_id:
                    return org
        # final fallback for common organisms when KEGG listing is unavailable
        for org in self._builtin_organisms(organism_id):
            if org["organism_id"] == organism_id or org.get("kegg_organism_code") == organism_id:
                self.store.upsert_organism(org)
                return org
        return self.store.get_organism(organism_id)

    def _organism_from_kegg(self, item: Dict[str, Any]) -> Dict[str, Any]:
        code = str(item.get("kegg_organism_code") or item.get("code") or "").strip()
        tnum = str(item.get("kegg_t_number") or item.get("id") or code).strip()
        name = str(item.get("scientific_name") or item.get("name") or code).strip()
        organism_id = code or tnum or name.lower().replace(" ", "_")
        return {
            "organism_id": organism_id,
            "scientific_name": name,
            "taxonomy_id": item.get("taxonomy_id"),
            "kegg_organism_code": code or None,
            "source": "KEGG",
            "url": item.get("url") or (f"https://www.kegg.jp/entry/gn:{tnum}" if tnum.startswith("T") else None),
            "provenance": _prov_list(item.get("provenance", [])),
            "limitations": list(item.get("limitations", [])),
        }

    # ---- build ----

    def build(self, organism_id: str, adapters: Dict[str, Any], *, max_pathways: int = 30, max_genes_per_pathway: int = 200, max_reactions: int = 1000) -> Dict[str, Any]:
        organism = self.get_organism(organism_id, adapters)
        if organism is None:
            raise KeyError(f"Organism not found: {organism_id}")
        self.store.upsert_organism(organism)
        build_id = uuid4().hex
        parameters = {
            "max_pathways": max_pathways,
            "max_genes_per_pathway": max_genes_per_pathway,
            "max_reactions": max_reactions,
        }
        build = self.store.start_build(organism["organism_id"], build_id, parameters)
        ctx = BuildContext(organism=organism, adapters=adapters, store=self.store, build_id=build_id, limitations=[])
        try:
            payload = self._build_payload(ctx, max_pathways=max_pathways, max_genes_per_pathway=max_genes_per_pathway, max_reactions=max_reactions)
            self.store.replace_build_content(
                build_id,
                reactions=payload["reactions"],
                compounds=payload["compounds"],
                participants=payload["participants"],
                proteins=payload["proteins"],
                evidence=payload["evidence"],
                sources=payload["sources"],
            )
            counts = {
                "reactions": len(payload["reactions"]),
                "compounds": len(payload["compounds"]),
                "participants": len(payload["participants"]),
                "proteins": len(payload["proteins"]),
                "evidence": len(payload["evidence"]),
            }
            limitations = _dedupe_str(ctx.limitations + payload.get("limitations", []))
            if counts.get("reactions", 0) == 0:
                limitations = _dedupe_str(limitations + [
                    "build completed but no organism-specific reactions were collected; COMPLETE means build process finished, not biological completeness"
                ])
            finalized = self.store.finalize_build(
                build_id,
                status=OrganismBuildStatus.COMPLETE,
                counts=counts,
                source_versions=payload.get("source_versions", {}),
                limitations=limitations,
            )
            return finalized
        except Exception as exc:
            self.store.fail_build(build_id, str(exc), limitations=_dedupe_str(ctx.limitations))
            raise

    def _build_payload(self, ctx: BuildContext, max_pathways: int, max_genes_per_pathway: int, max_reactions: int) -> Dict[str, Any]:
        kegg = ctx.adapters.get("KEGG")
        uniprot = ctx.adapters.get("UniProt")
        if kegg is None:
            raise RuntimeError("KEGG adapter required for organism build")
        org_code = ctx.organism.get("kegg_organism_code") or ctx.organism.get("organism_id")
        pathways = []
        try:
            pathways = kegg.list_pathways(org_code)[:max_pathways]
        except Exception as exc:
            ctx.limitations.append(f"KEGG list_pathways failed for {org_code}: {exc}")

        reaction_records: Dict[str, Dict[str, Any]] = {}
        evidence_rows: List[Dict[str, Any]] = []
        protein_rows: List[Dict[str, Any]] = []
        source_rows = []

        for pathway in pathways:
            pid = pathway.get("id")
            if not pid:
                continue
            genes = []
            try:
                genes = kegg.link_genes_to_pathway(org_code, pid)[:max_genes_per_pathway]
            except Exception as exc:
                ctx.limitations.append(f"KEGG link genes failed for {pid}: {exc}")
                continue
            for gene in genes:
                gene_ref = f"{org_code}:{gene}" if ":" not in gene else gene
                rxn_ids = []
                ec_ids = []
                try:
                    rxn_ids = kegg.link_reactions_to_gene(gene_ref)
                except Exception as exc:
                    ctx.limitations.append(f"KEGG link reactions failed for {gene_ref}: {exc}")
                try:
                    ec_ids = kegg.link_enzymes_to_gene(gene_ref)
                except Exception:
                    ec_ids = []
                for rid in rxn_ids:
                    if len(reaction_records) >= max_reactions and rid not in reaction_records:
                        ctx.limitations.append(f"reaction limit reached ({max_reactions}); build is incomplete")
                        break
                    rec = reaction_records.get(rid)
                    if rec is None:
                        try:
                            kegg_rxn = kegg.get_reaction(rid)
                        except Exception as exc:
                            ctx.limitations.append(f"KEGG get_reaction failed for {rid}: {exc}")
                            continue
                        rec = self._reaction_from_kegg(ctx.organism, kegg_rxn)
                        reaction_records[rid] = rec
                    # direct organism evidence: organism gene linked to reaction
                    ev = self._evidence_row(
                        ctx,
                        reaction_id=rec["reaction_id"],
                        status=OrganismReactionAssociationStatus.DIRECT_ORGANISM_ANNOTATION.value,
                        claim=f"KEGG gene {gene_ref} linked to reaction {rid} in organism {org_code}",
                        evidence_status=EvidenceStatus.DATABASE_CURATED.value,
                        source=SourceName.KEGG.value,
                        record_id=gene_ref,
                        url=f"https://rest.kegg.jp/link/reaction/{gene_ref}",
                        provenance=rec.get("provenance", []),
                        limitations=[
                            "Gene-reaction linkage is direct organism annotation; pathway membership alone is not used as proof",
                            "Do not infer this link from EC or pathway membership when gene-reaction endpoint is empty",
                        ],
                    )
                    evidence_rows.append(ev)
                    rec.setdefault("_ec_from_genes", [])
                    for ec in ec_ids:
                        if ec not in rec["_ec_from_genes"]:
                            rec["_ec_from_genes"].append(ec)
                if not rxn_ids and ec_ids:
                    ctx.limitations.append(
                        f"KEGG returned enzyme ECs but no direct gene-reaction links for {gene_ref}; EC mapping was not promoted to DIRECT_ORGANISM_ANNOTATION"
                    )

        # UniProt taxon-filtered protein evidence by EC
        if uniprot is not None and ctx.organism.get("taxonomy_id"):
            tax = ctx.organism.get("taxonomy_id")
            for rid, rec in list(reaction_records.items()):
                ecs = _dedupe_str(rec.get("ec_numbers", []) + rec.get("_ec_from_genes", []))
                for ec in ecs:
                    try:
                        hits = uniprot.search_by_ec(ec, limit=5, taxonomy_id=tax, reviewed_only=False)
                    except Exception as exc:
                        ctx.limitations.append(f"UniProt search failed for EC {ec} taxon {tax}: {exc}")
                        continue
                    for hit in hits:
                        if str(hit.get("taxonomy_id")) not in {str(tax), "", "None"} and hit.get("taxonomy_id") is not None:
                            continue
                        protein_rows.append(self._protein_row(ctx, rec["reaction_id"], ec, hit))
                        evidence_rows.append(self._evidence_row(
                            ctx,
                            reaction_id=rec["reaction_id"],
                            status=OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value,
                            claim=f"UniProt {hit.get('accession')} matches EC {ec} for taxonomy {tax}",
                            evidence_status=EvidenceStatus.DATABASE_CURATED.value if hit.get("reviewed") else EvidenceStatus.UNKNOWN.value,
                            source=SourceName.UNIPROT.value,
                            record_id=str(hit.get("accession")),
                            url=str(hit.get("url") or ""),
                            provenance=_prov_list([hit.get("provenance")] if isinstance(hit.get("provenance"), dict) else hit.get("provenance", [])),
                            limitations=[
                                "Taxon-filtered UniProt EC hit supports organism protein evidence; EC equality alone is not reaction identity proof",
                                f"Matched via EC query: {ec}",
                            ],
                            meta={"ec_query": ec, "taxonomy_id": tax},
                        ))
        elif uniprot is not None:
            ctx.limitations.append("organism taxonomy_id missing; UniProt taxon-filtered evidence skipped")

        # Finalize reaction rows
        reactions_out = []
        compounds_map: Dict[str, Dict[str, Any]] = {}
        participants_out = []
        for rid, rec in reaction_records.items():
            rec_evidence = [e for e in evidence_rows if e["reaction_id"] == rec["reaction_id"]]
            rec_proteins = [p for p in protein_rows if p["reaction_id"] == rec["reaction_id"]]
            rec["association_status"] = derive_association_status(rec_evidence)
            rec["build_id"] = ctx.build_id
            rec["ec_numbers_json"] = _dump(_dedupe_str(rec.get("ec_numbers", []) + rec.get("_ec_from_genes", [])))
            rec["evidence_json"] = _dump([{
                "status": e["status"], "claim": e["claim"], "source": e["source"], "record_id": e["record_id"]
            } for e in rec_evidence])
            rec["limitations_json"] = _dump(_dedupe_str(rec.get("limitations", [])))
            rec["provenance_json"] = _dump(rec.get("provenance", []))
            # balance - use curated reaction ID; never auto-correct equation
            try:
                balance_id = rec.get("kegg_reaction_id") or rec.get("rhea_reaction_id") or rec.get("reaction_id")
                bal = balance_reaction(balance_id, ctx.adapters)
                rec["balance_json"] = _dump(bal.model_dump(mode="json") if hasattr(bal, "model_dump") else bal)
            except Exception as exc:
                rec["balance_json"] = _dump({"status": "INSUFFICIENT_DATA", "error": str(exc), "limitations": [str(exc)]})

            participants = rec.pop("_participants", {"substrates": [], "products": []})
            rec.pop("_ec_from_genes", None)
            rec.pop("ec_numbers", None)
            rec.pop("provenance", None)
            rec.pop("limitations", None)
            reactions_out.append(rec)

            for side in ("substrates", "products"):
                for p in participants.get(side, []):
                    cid = p["compound_id"]
                    compounds_map.setdefault(cid, {
                        "build_id": ctx.build_id,
                        "organism_id": ctx.organism["organism_id"],
                        "compound_id": cid,
                        "name": p.get("name"),
                        "formula": None,
                        "charge": None,
                        "source_ids_json": _dump({"KEGG": cid} if cid.startswith("C") else {}),
                        "provenance_json": _dump([]),
                        "limitations_json": _dump(["compound metadata not fully resolved during organism build"]),
                    })
                    participants_out.append({
                        "build_id": ctx.build_id,
                        "organism_id": ctx.organism["organism_id"],
                        "reaction_id": rec["reaction_id"],
                        "compound_id": cid,
                        "side": "substrate" if side == "substrates" else "product",
                        "coefficient": p.get("coefficient"),
                        "coefficient_text": str(p.get("coefficient_text") or p.get("coefficient") or "1"),
                        "role": p.get("legacy_role", "unknown"),
                        "participant_role": _normalize_role(cid, side),
                        "source": rec.get("source", "KEGG"),
                        "role_evidence_json": _dump([]),
                        "role_provenance_json": _dump([]),
                        "role_limitations_json": _dump(["participant role not confirmed by curated evidence; marked UNKNOWN"]),
                    })

        # Dedupe evidence/proteins

        # Dedupe evidence/proteins
        evidence_rows = self._dedupe_evidence(evidence_rows)
        protein_rows = self._dedupe_proteins(protein_rows)

        return {
            "reactions": reactions_out,
            "compounds": list(compounds_map.values()),
            "participants": participants_out,
            "proteins": protein_rows,
            "evidence": evidence_rows,
            "sources": [],
            "source_versions": {},
            "limitations": _dedupe_str(ctx.limitations),
        }

    def _reaction_from_kegg(self, organism: Dict[str, Any], kegg_rxn: Dict[str, Any]) -> Dict[str, Any]:
        rid = str(kegg_rxn.get("id") or "").strip()
        equation = str(kegg_rxn.get("equation") or "").strip()
        parsed = parse_equation_detailed(equation)
        participants = {"substrates": [], "products": []}
        for side in ("substrates", "products"):
            for item in getattr(parsed, side, []):
                participants[side].append({
                    "compound_id": item.compound_id,
                    "coefficient": item.coefficient,
                    "coefficient_text": str(item.coefficient) if item.coefficient is not None else "?",
                    "legacy_role": "substrate" if side == "substrates" else "product",
                })
        return {
            "build_id": None,
            "organism_id": organism["organism_id"],
            "reaction_id": rid,
            "source": "KEGG",
            "source_record_ids_json": _dump({"KEGG": rid}),
            "kegg_reaction_id": rid,
            "rhea_reaction_id": None,
            "name": str(kegg_rxn.get("name") or rid),
            "equation": equation,
            "equation_direction": str(getattr(parsed.direction, "value", parsed.direction) if parsed else "UNKNOWN"),
            "reversibility": "UNKNOWN",
            "association_status": OrganismReactionAssociationStatus.UNKNOWN.value,
            "ec_numbers_json": _dump(_dedupe_str(kegg_rxn.get("ec_numbers", []))),
            "evidence_json": _dump([]),
            "provenance_json": _dump(_prov_list(kegg_rxn.get("provenance", []))),
            "limitations_json": _dump([]),
            "balance_json": _dump({}),
            "_participants": participants,
            "ec_numbers": _dedupe_str(kegg_rxn.get("ec_numbers", [])),
            "provenance": _prov_list(kegg_rxn.get("provenance", [])),
            "limitations": list(kegg_rxn.get("limitations", [])),
        }

    def _evidence_row(self, ctx: BuildContext, *, reaction_id: str, status: str, claim: str, evidence_status: str, source: str, record_id: str, url: str, provenance: List[Dict[str, Any]], limitations: List[str], meta: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        row = {
            "build_id": ctx.build_id,
            "organism_id": ctx.organism["organism_id"],
            "reaction_id": reaction_id,
            "status": status,
            "claim": claim,
            "evidence_status": evidence_status,
            "source": source,
            "record_id": record_id,
            "url": url,
            "eco_codes_json": _dump([]),
            "provenance_json": _dump(provenance),
            "limitations_json": _dump(_dedupe_str(limitations)),
        }
        if meta:
            row["_meta"] = meta
        return row

    def _protein_row(self, ctx: BuildContext, reaction_id: str, ec: str, hit: Dict[str, Any]) -> Dict[str, Any]:
        return {
            "build_id": ctx.build_id,
            "organism_id": ctx.organism["organism_id"],
            "reaction_id": reaction_id,
            "accession": str(hit.get("accession") or ""),
            "name": str(hit.get("name") or ""),
            "reviewed": bool(hit.get("reviewed")),
            "ec_numbers_json": _dump([ec]),
            "source": "UniProt",
            "url": str(hit.get("url") or ""),
            "claim": f"UniProt {hit.get('accession')} associated via EC {ec}",
            "evidence_status": EvidenceStatus.DATABASE_CURATED.value if hit.get("reviewed") else EvidenceStatus.UNKNOWN.value,
            "provenance_json": _dump(_prov_list([hit.get("provenance")] if isinstance(hit.get("provenance"), dict) else hit.get("provenance", []))),
            "limitations_json": _dump([
                "protein link is EC/taxon evidence; does not prove reaction identity by EC alone",
                f"Matched via EC query: {ec}",
            ]),
            "_meta": {"ec_query": ec},
        }

    def _dedupe_evidence(self, rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Dedupe evidence while preserving assertions.

        - KEGG gene-reaction links: dedupe by reaction+status+source+record_id (gene).
        - UniProt EC/taxon evidence: same accession may be found via multiple EC queries;
          keep one evidence row per reaction+status+source+accession and aggregate EC queries
          in claim/provenance/limitations. Different accessions/sources/reactions remain separate.
        """
        seen: Dict[Tuple[str, ...], Dict[str, Any]] = {}
        order: List[Tuple[str, ...]] = []
        for r in rows:
            meta = r.pop("_meta", None) or {}
            status = str(r.get("status", ""))
            source = str(r.get("source", ""))
            reaction_id = str(r.get("reaction_id", ""))
            record_id = str(r.get("record_id", ""))
            if source == SourceName.UNIPROT.value and status == OrganismReactionAssociationStatus.UNIPROT_ORGANISM_EVIDENCE.value:
                key = (reaction_id, status, source, record_id)
                existing = seen.get(key)
                ec = str(meta.get("ec_query") or "").strip()
                if existing is None:
                    if ec:
                        existing_meta = existing or {}
                        r["_ec_queries"] = [ec]
                        r["claim"] = self._uniprot_ec_claim(record_id, r.get("_ec_queries", [ec]), ctx_taxonomy=meta.get("taxonomy_id"))
                        r["limitations_json"] = _dump(_dedupe_str([
                            x for x in _load(r.get("limitations_json"), [])
                            if not str(x).startswith("Matched via EC quer")
                        ] + [f"Matched via EC queries: {', '.join(r['_ec_queries'])}"]))
                    seen[key] = r
                    order.append(key)
                else:
                    if ec:
                        ecs = _dedupe_str(existing.get("_ec_queries", []) + [ec])
                        existing["_ec_queries"] = ecs
                        existing["claim"] = self._uniprot_ec_claim(record_id, ecs, ctx_taxonomy=meta.get("taxonomy_id"))
                        existing["limitations_json"] = _dump(_dedupe_str([
                            x for x in _load(existing.get("limitations_json"), [])
                            if not str(x).startswith("Matched via EC quer")
                        ] + [f"Matched via EC queries: {', '.join(ecs)}"]))
                        prov = _load(existing.get("provenance_json"), [])
                        new_prov = _load(r.get("provenance_json"), [])
                        # preserve provenance objects; avoid exact duplicates
                        seen_prov = {json.dumps(p, sort_keys=True, default=str) for p in prov}
                        for p in new_prov:
                            jp = json.dumps(p, sort_keys=True, default=str)
                            if jp not in seen_prov:
                                prov.append(p)
                                seen_prov.add(jp)
                        existing["provenance_json"] = _dump(prov)
                continue

            key = (reaction_id, status, source, record_id, str(r.get("claim", "")))
            if key in seen:
                continue
            seen[key] = r
            order.append(key)

        out = []
        for key in order:
            row = seen[key]
            row.pop("_ec_queries", None)
            out.append(row)
        return out

    def _uniprot_ec_claim(self, accession: str, ecs: List[str], ctx_taxonomy: Any = None) -> str:
        ecs = _dedupe_str(ecs)
        if len(ecs) == 1:
            base = f"UniProt {accession} matches EC {ecs[0]}"
        else:
            base = f"UniProt {accession} matches ECs {', '.join(ecs)}"
        if ctx_taxonomy is not None:
            base += f" for taxonomy {ctx_taxonomy}"
        return base

    def _dedupe_proteins(self, rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Dedupe protein links by accession+reaction+source, aggregating EC queries.

        EC equality is not reaction identity proof; aggregation preserves EC provenance.
        """
        seen: Dict[Tuple[str, str, str], Dict[str, Any]] = {}
        order: List[Tuple[str, str, str]] = []
        for r in rows:
            meta = r.pop("_meta", None) or {}
            key = (str(r.get("reaction_id", "")), str(r.get("accession", "")), str(r.get("source", "")))
            ec = str(meta.get("ec_query") or "").strip()
            existing = seen.get(key)
            if existing is None:
                ecs = _dedupe_str(_load(r.get("ec_numbers_json"), []) + ([ec] if ec else []))
                r["ec_numbers_json"] = _dump(ecs)
                r["claim"] = f"UniProt {r.get('accession')} associated via ECs {', '.join(ecs)}" if len(ecs) != 1 else f"UniProt {r.get('accession')} associated via EC {ecs[0]}"
                r["limitations_json"] = _dump(_dedupe_str([
                    x for x in _load(r.get("limitations_json"), [])
                    if not str(x).startswith("Matched via EC quer")
                ] + ([f"Matched via EC queries: {', '.join(ecs)}"] if ecs else [])))
                seen[key] = r
                order.append(key)
                continue
            ecs = _dedupe_str(_load(existing.get("ec_numbers_json"), []) + _load(r.get("ec_numbers_json"), []) + ([ec] if ec else []))
            existing["ec_numbers_json"] = _dump(ecs)
            existing["claim"] = f"UniProt {existing.get('accession')} associated via ECs {', '.join(ecs)}" if len(ecs) != 1 else f"UniProt {existing.get('accession')} associated via EC {ecs[0]}"
            existing["limitations_json"] = _dump(_dedupe_str([
                x for x in _load(existing.get("limitations_json"), []) + _load(r.get("limitations_json"), [])
                if not str(x).startswith("Matched via EC quer")
            ] + ([f"Matched via EC queries: {', '.join(ecs)}"] if ecs else [])))
            prov = _load(existing.get("provenance_json"), [])
            seen_prov = {json.dumps(p, sort_keys=True, default=str) for p in prov}
            for p in _load(r.get("provenance_json"), []):
                jp = json.dumps(p, sort_keys=True, default=str)
                if jp not in seen_prov:
                    prov.append(p)
                    seen_prov.add(jp)
            existing["provenance_json"] = _dump(prov)
            if not existing.get("name") and r.get("name"):
                existing["name"] = r["name"]
            existing["reviewed"] = bool(existing.get("reviewed") or r.get("reviewed"))
        return [seen[k] for k in order]

    # ---- reads / export ----

    def get_network(self, organism_id: str, adapters: Dict[str, Any], **filters: Any) -> Dict[str, Any]:
        build = self.store.get_active_build(organism_id)
        if build is None:
            # allow auto-build? No, explicit build endpoint exists; return empty with limitation.
            return {"organism_id": organism_id, "build": None, "reactions": [], "limitations": ["no active organism build; call POST /organisms/{id}/build"]}
        reactions = self.store.get_reactions(organism_id, build_id=build["build_id"], **filters)
        return {"organism_id": organism_id, "build": build, "reactions": reactions, "limitations": build.get("limitations", [])}

    def quality(self, organism_id: str) -> Dict[str, Any]:
        build = self.store.get_active_build(organism_id)
        if build is None:
            return {"organism_id": organism_id, "limitations": ["no active organism build"]}
        reactions = self.store.get_reactions(organism_id, build_id=build["build_id"], limit=5000)
        assoc = Counter()
        bal = Counter()
        unknown_roles = 0
        compounds = set()
        for r in reactions:
            assoc[str(r.get("organism_association_status", "UNKNOWN"))] += 1
            bal[str((r.get("balance") or {}).get("status", "INSUFFICIENT_DATA"))] += 1
            for p in r.get("substrates", []) + r.get("products", []):
                compounds.add(p.get("compound_id"))
                if str(p.get("participant_role", "UNKNOWN")) == "UNKNOWN":
                    unknown_roles += 1
        return {
            "organism_id": organism_id,
            "build_id": build["build_id"],
            "version": build["version"],
            "reaction_count": len(reactions),
            "metabolite_count": len(compounds),
            "association_status_counts": dict(assoc),
            "balance_status_counts": dict(bal),
            "unknown_participant_roles": unknown_roles,
            "limitations": build.get("limitations", []),
        }

    def export(self, organism_id: str) -> Dict[str, Any]:
        payload = self.store.get_network_export(organism_id)
        if payload is None:
            return {"organism_id": organism_id, "limitations": ["no active organism build"]}
        build = payload["build"]
        reactions = payload["reactions"]
        compounds = payload["compounds"]
        cobra_metabolites = []
        for c in compounds:
            cobra_metabolites.append({
                "id": c["compound_id"],
                "name": c.get("name"),
                "compartment": None,
                "formula": c.get("formula"),
                "charge": c.get("charge"),
                "sources": list((c.get("source_ids") or {}).keys()),
                "limitations": c.get("limitations", []) + ["compartment unknown; COBRApy-ready placeholder only"],
            })
        cobra_reactions = []
        for r in reactions:
            mets = {}
            for p in r.get("substrates", []):
                coeff = p.get("coefficient")
                if coeff is None:
                    continue
                mets[p["compound_id"]] = mets.get(p["compound_id"], 0.0) - float(coeff)
            for p in r.get("products", []):
                coeff = p.get("coefficient")
                if coeff is None:
                    continue
                mets[p["compound_id"]] = mets.get(p["compound_id"], 0.0) + float(coeff)
            cobra_reactions.append({
                "id": r["reaction_id"],
                "name": r.get("name") or r["reaction_id"],
                "equation": r.get("equation", ""),
                "metabolites": mets,
                "lower_bound": None,
                "upper_bound": None,
                "reversibility": r.get("reversibility", "UNKNOWN"),
                "gene_reaction_rule": None,
                "compartments": [],
                "sources": _dedupe_str([r.get("source")] + list((r.get("source_record_ids") or {}).keys())),
                "organism_id": organism_id,
                "limitations": _dedupe_str(r.get("limitations", []) + ["no FBA; flux bounds unset"]),
            })
        return {
            "organism_id": organism_id,
            "build": build,
            "model": {
                "organism_id": organism_id,
                "build_id": build["build_id"],
                "version": build["version"],
                "metabolites": cobra_metabolites,
                "reactions": cobra_reactions,
                "compartments": [],
                "sources": _dedupe_str([r.get("source") for r in reactions]),
                "provenance": [],
                "limitations": _dedupe_str(build.get("limitations", []) + [
                    "COBRApy-ready internal representation only; no FBA performed",
                    "missing compartments/flux bounds/transport/biomass/exchange reactions are not invented",
                ]),
            },
            "reactions": reactions,
            "compounds": compounds,
        }