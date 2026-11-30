"""KEGG REST adapter.

KEGG curates compounds, reactions and reference pathways/modules.  It does
not provide protein sequences or physiological flux measurements.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Tuple

from ..models import (
    Provenance,
    SOURCE_CAPABILITIES,
    SourceName,
)
from .base import CacheResult, SourceAdapter

_EC_RE = re.compile(r"\b\d+\.\d+\.\d+(?:\.\d+)?\b")
_ORTHOLOGY_RE = re.compile(
    r"^(K\d+(?:,K\d+)*)\s+(.+?)"
    r"(?:\s+\[EC:([^\]]+)\])?"
    r"(?:\s+\[RN:([^\]]+)\])?\s*$"
)


def parse_flat(text: str) -> Dict[str, List[str]]:
    """Parse the KEGG flat-file format into {FIELD: [value, ...]}."""

    result: Dict[str, List[str]] = {}
    current: Optional[str] = None
    for line in text.splitlines():
        if not line.strip() or line.strip() == "///":
            continue
        if line[:12].strip():
            current = line[:12].strip()
            result.setdefault(current, []).append(line[12:].strip())
        elif current:
            result[current].append(line.strip())
    return result


def _tokens(values: List[str]) -> List[str]:
    return [token for value in values for token in value.split()]


class KEGGAdapter(SourceAdapter):
    name = SourceName.KEGG
    base_url = "https://rest.kegg.jp"
    capabilities = SOURCE_CAPABILITIES[SourceName.KEGG]
    default_ttl = 86400

    def _provenance(
        self,
        record_id: str,
        field: str,
        claim: str,
        cache: CacheResult,
        raw: Optional[str] = None,
        limitations: Optional[List[str]] = None,
    ) -> Provenance:
        return Provenance(
            source=self.name,
            record_id=record_id,
            url=f"https://www.kegg.jp/entry/{record_id}",
            field=field,
            claim=claim,
            method="KEGG REST flat-file parsing",
            retrieved_at=cache.retrieved_at,
            raw_excerpt=raw[:500] if raw else None,
            limitations=(limitations or []) + (
                ["served from stale cache"] if cache.stale else []
            ),
        )

    def _flat(self, path: str) -> Tuple[Dict[str, List[str]], CacheResult]:
        cache = self.get_text(path)
        return parse_flat(cache.data), cache

    @staticmethod
    def _meta(data: Dict[str, Any], cache: CacheResult) -> Dict[str, Any]:
        data["_retrieved_at"] = cache.retrieved_at
        data["_stale"] = cache.stale
        return data

    def find_compound(self, name: str) -> List[Dict[str, Any]]:
        from urllib.parse import quote

        cache = self.get_text("/find/compound/" + quote(name, safe=""))
        hits = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            identifier, description = line.split("\t", 1)
            hits.append(
                self._meta(
                    {
                        "id": identifier,
                        "name": description.split(";", 1)[0].strip(),
                        "names": [n.strip() for n in description.split(";")],
                        "url": f"https://www.kegg.jp/entry/{identifier}",
                        "find_provenance": self._provenance(
                            identifier,
                            "find/compound",
                            f"Name search '{name}' returned {identifier}: {description}",
                            cache,
                            raw=line,
                            limitations=[
                                "name search is a lookup hint, not structure identity"
                            ],
                        ),
                    },
                    cache,
                )
            )
        return hits

    def get_compound(self, compound_id: str) -> Dict[str, Any]:
        if ":" in compound_id:
            identifier = compound_id
        elif compound_id.upper().startswith("C"):
            identifier = "cpd:" + compound_id
        else:
            identifier = "cpd:C" + compound_id
        path = "/get/" + identifier
        flat, cache = self._flat(path)
        entry = (flat.get("ENTRY") or [""])[0].split()[0]
        pathways = []
        for line in flat.get("PATHWAY", []):
            parts = line.split(None, 1)
            if len(parts) == 2:
                pathways.append({"id": parts[0], "name": parts[1]})
        # KEGG often writes the stereochemically specific form in reactions
        # (e.g. C00267 alpha-D-Glucose) and points back to the general
        # compound (C00031 D-Glucose) in COMMENT [CPD:...].
        related_ids = []
        for line in flat.get("COMMENT", []):
            related_ids.extend(re.findall(r"\[CPD:(C\d+)\]", line))
        chebi_ids = []
        for line in flat.get("DBLINKS", []):
            chebi_ids.extend(re.findall(r"ChEBI:\s*(\d+)", line))
        return self._meta(
            {
                "id": entry,
                "names": flat.get("NAME", []),
                "formula": (flat.get("FORMULA") or [None])[0],
                "exact_mass": (flat.get("EXACT_MASS") or [None])[0],
                "molecular_weight": (flat.get("MOL_WEIGHT") or [None])[0],
                "related_ids": sorted(set(related_ids)),
                "chebi_ids": [
                    f"CHEBI:{value}" for value in sorted(set(chebi_ids))
                ],
                "pathways": pathways,
                "reaction_ids": _tokens(flat.get("REACTION", [])),
                "url": f"https://www.kegg.jp/entry/{entry}",
                "provenance": [
                    self._provenance(
                        entry,
                        "ENTRY/FORMULA/PATHWAY",
                        f"Compound record {entry}: {(flat.get('FORMULA') or [''])[0]}",
                        cache,
                    )
                ],
            },
            cache,
        )

    def link_pathways(self, compound_id: str) -> List[str]:
        cid = compound_id if ":" in compound_id else "cpd:" + compound_id
        cache = self.get_text("/link/pathway/" + cid)
        return [
            line.split("\t", 1)[1].replace("path:", "")
            for line in cache.data.splitlines()
            if "\t" in line and "path:" in line
        ]

    def link_modules(self, pathway_id: str) -> List[str]:
        pid = pathway_id if ":" in pathway_id else "path:" + pathway_id
        cache = self.get_text("/link/module/" + pid)
        return [
            line.split("\t", 1)[1].replace("md:", "")
            for line in cache.data.splitlines()
            if "\t" in line and "md:" in line
        ]

    def get_pathway(self, pathway_id: str) -> Dict[str, Any]:
        pid = pathway_id if ":" in pathway_id else "path:" + pathway_id
        flat, cache = self._flat("/get/" + pid)
        entry = (flat.get("ENTRY") or [""])[0].split()[0]
        return self._meta(
            {
                "id": entry,
                "name": (flat.get("NAME") or [""])[0].rstrip(";"),
                "description": (flat.get("DESCRIPTION") or [None])[0],
                "class": (flat.get("CLASS") or [None])[0],
                "url": f"https://www.kegg.jp/entry/{entry}",
                "provenance": [
                    self._provenance(
                        entry,
                        "NAME/DESCRIPTION",
                        (flat.get("NAME") or [""])[0],
                        cache,
                        raw=(flat.get("DESCRIPTION") or [None])[0],
                    )
                ],
            },
            cache,
        )

    def get_module(self, module_id: str) -> Dict[str, Any]:
        mid = module_id if ":" in module_id else "md:" + module_id
        flat, cache = self._flat("/get/" + mid)
        entry = (flat.get("ENTRY") or [""])[0].split()[0]
        reactions: List[Dict[str, Any]] = []
        for line in flat.get("ORTHOLOGY", []):
            match = _ORTHOLOGY_RE.match(line.strip())
            if not match:
                continue
            ko, description, ec_raw, rn_raw = match.groups()
            reactions.append(
                {
                    "ko": [k for k in ko.split(",")],
                    "enzyme_name": description.strip(),
                    "ec_numbers": (
                        [e for e in _EC_RE.findall(ec_raw)] if ec_raw else []
                    ),
                    "reaction_ids": rn_raw.split() if rn_raw else [],
                }
            )
        name = (flat.get("NAME") or [""])[0].rstrip(";")
        return self._meta(
            {
                "id": entry,
                "name": name,
                "class": (flat.get("CLASS") or [None])[0],
                "pathway_ids": _tokens(flat.get("PATHWAY", [])),
                "reactions": reactions,
                "complete_organisms": [
                    {
                        "code": line.split(None, 1)[0],
                        "name": (
                            line.split(None, 1)[1]
                            if len(line.split(None, 1)) > 1
                            else ""
                        ),
                    }
                    for line in flat.get("COMPLETE", [])
                ],
                "url": f"https://www.kegg.jp/entry/{entry}",
                "provenance": [
                    self._provenance(
                        entry,
                        "NAME",
                        name,
                        cache,
                        limitations=[
                            "module name may encode an intended direction, not a "
                            "measured physiological flux"
                        ],
                    )
                ],
            },
            cache,
        )

    def get_reaction(self, reaction_id: str) -> Dict[str, Any]:
        rid = reaction_id if ":" in reaction_id else "rn:" + reaction_id
        flat, cache = self._flat("/get/" + rid)
        entry = (flat.get("ENTRY") or [""])[0].split()[0]
        equation = (flat.get("EQUATION") or [""])[0]
        return self._meta(
            {
                "id": entry,
                "name": (flat.get("NAME") or [""])[0].rstrip(";"),
                "definition": (flat.get("DEFINITION") or [None])[0],
                "equation": equation,
                "ec_numbers": _EC_RE.findall(" ".join(flat.get("ENZYME", []))),
                "url": f"https://www.kegg.jp/entry/{entry}",
                "provenance": [
                    self._provenance(
                        entry, "EQUATION", f"Equation: {equation}", cache
                    ),
                    self._provenance(
                        entry,
                        "ENZYME",
                        "EC numbers: "
                        + ", ".join(_EC_RE.findall(" ".join(flat.get("ENZYME", [])))),
                        cache,
                    ),
                ],
            },
            cache,
        )

    # ---- Stage 3.3 organism helpers (additive, offline-fixture friendly) ----

    def list_organisms(self) -> List[Dict[str, Any]]:
        """Parse KEGG /list/organism table.

        Format: T-number <tab> org_code <tab> scientific_name <tab> lineage
        """
        cache = self.get_text("/list/organism")
        rows: List[Dict[str, Any]] = []
        for line in cache.data.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            t_number, org_code, name = parts[0].strip(), parts[1].strip(), parts[2].strip()
            lineage = parts[3].strip() if len(parts) > 3 else ""
            rows.append(
                self._meta(
                    {
                        "kegg_t_number": t_number,
                        "kegg_organism_code": org_code,
                        "scientific_name": name,
                        "lineage": lineage,
                        "url": f"https://www.kegg.jp/entry/gn:{t_number}",
                        "provenance": [
                            self._provenance(
                                t_number,
                                "list/organism",
                                f"KEGG organism {org_code}: {name}",
                                cache,
                                raw=line,
                                limitations=[
                                    "KEGG organism listing is a curated index; it does not prove reaction-level presence"
                                ],
                            )
                        ],
                    },
                    cache,
                )
            )
        return rows

    def get_organism_info(self, org_code: str) -> Optional[Dict[str, Any]]:
        """Targeted organism lookup via /info/<org>. More robust when /list/organism fails."""
        code = org_code.strip().lower()
        if not code or not re.fullmatch(r"[a-z]{3,4}", code):
            return None
        cache = self.get_text(f"/info/{code}")
        text = cache.data.strip()
        if not text or text.startswith("ERROR") or text.startswith("error"):
            return None
        # Common format: "hsa	Homo sapiens (human)\n..."
        lines = [l for l in text.splitlines() if l.strip()]
        if not lines:
            return None
        first = lines[0]
        if "\t" in first:
            c, name = first.split("\t", 1)
            c = c.strip().lower()
            name = name.strip()
        else:
            c, name = code, first.strip()
        if not c:
            return None
        tnum = ""
        for l in lines[1:]:
            m = re.search(r"(T\d{5})", l)
            if m:
                tnum = m.group(1)
                break
        item = {
            "kegg_organism_code": c,
            "scientific_name": name,
            "kegg_t_number": tnum,
            "url": f"https://www.kegg.jp/entry/gn:{tnum}" if tnum else f"https://rest.kegg.jp/info/{c}",
            "provenance": [self._provenance(
                tnum or c, "info/organism", f"KEGG organism info {c}: {name}", cache, raw=first,
                limitations=["Targeted info lookup; not a full organism registry listing."]
            )],
        }
        return self._meta(item, cache)

    def find_organism(self, query: str) -> List[Dict[str, Any]]:
        needle = query.strip().lower()
        if not needle:
            return []
        # Targeted shortcut for organism codes (hsa, mmu, etc.) - works even when /list/organism fails.
        if re.fullmatch(r"[a-z]{3,4}", needle):
            try:
                info = self.get_organism_info(needle)
                if info:
                    return [info]
            except Exception:
                pass
        # Prefer exact code match, then substring on name/code.
        try:
            items = self.list_organisms()
        except Exception:
            # Last resort: try info lookup if query looks like code
            if re.fullmatch(r"[a-z]{3,4}", needle):
                try:
                    info = self.get_organism_info(needle)
                    return [info] if info else []
                except Exception:
                    return []
            return []
        matches = []
        for item in items:
            code = str(item.get("kegg_organism_code", "")).lower()
            name = str(item.get("scientific_name", "")).lower()
            tnum = str(item.get("kegg_t_number", "")).lower()
            score = 0
            if needle in {code, tnum, name}:
                score = 3
            elif needle in code or needle in name:
                score = 2
            elif any(needle in token for token in name.replace("(", " ").replace(")", " ").split()):
                score = 1
            if score:
                matches.append((score, item))
        matches.sort(key=lambda x: (-x[0], x[1].get("scientific_name", "")))
        return [item for _, item in matches]

    def list_pathways(self, org_code: str) -> List[Dict[str, Any]]:
        code = org_code.strip()
        cache = self.get_text(f"/list/pathway/{code}")
        items = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            pid, name = line.split("\t", 1)
            pid = pid.replace("path:", "").strip()
            items.append(
                self._meta(
                    {
                        "id": pid,
                        "name": name.strip(),
                        "organism_code": code,
                        "url": f"https://www.kegg.jp/entry/{pid}",
                        "provenance": [
                            self._provenance(
                                pid,
                                "list/pathway",
                                f"Organism-specific KEGG pathway {pid}: {name.strip()}",
                                cache,
                                raw=line,
                                limitations=[
                                    "organism-specific pathway listing is not proof for every reaction in the reference map"
                                ],
                            )
                        ],
                    },
                    cache,
                )
            )
        return items

    def link_pathway_genes(self, pathway_id: str) -> List[str]:
        pid = pathway_id if ":" in pathway_id else "path:" + pathway_id
        cache = self.get_text("/link/" + pid.split(":", 1)[0].replace("path", "") + "/" + pid.replace("path:", ""))
        # Fallback for unusual formats; most calls should use explicit org form below.
        genes = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, gene = line.split("\t", 1)
            gene = gene.strip()
            if gene:
                genes.append(gene)
        return genes

    def link_genes_to_pathway(self, org_code: str, pathway_id: str) -> List[str]:
        """KEGG /link/<org>/<pathway_id> returns organism genes linked to pathway."""
        code = org_code.strip()
        pid = pathway_id.replace("path:", "").strip()
        cache = self.get_text(f"/link/{code}/{pid}")
        genes = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, gene = line.split("\t", 1)
            gene = gene.strip()
            if gene:
                genes.append(gene.replace(f"{code}:", ""))
        return genes

    def link_pathways_to_gene(self, gene_id: str) -> List[str]:
        gid = gene_id.strip()
        cache = self.get_text(f"/link/pathway/{gid}")
        pathways = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, pid = line.split("\t", 1)
            pid = pid.replace("path:", "").strip()
            if pid:
                pathways.append(pid)
        return pathways

    def link_reactions_to_gene(self, gene_id: str) -> List[str]:
        gid = gene_id.strip()
        # KEGG supports /link/reaction/<gene>; keep parsing tolerant.
        cache = self.get_text(f"/link/reaction/{gid}")
        reactions = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, rid = line.split("\t", 1)
            rid = rid.replace("rn:", "").strip()
            if rid:
                reactions.append(rid)
        return reactions

    def link_enzymes_to_gene(self, gene_id: str) -> List[str]:
        gid = gene_id.strip()
        cache = self.get_text(f"/link/enzyme/{gid}")
        enzymes = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, ec = line.split("\t", 1)
            ec = ec.replace("ec:", "").strip()
            if ec:
                enzymes.append(ec)
        return enzymes

    def link_ko_to_gene(self, gene_id: str) -> List[str]:
        gid = gene_id.strip()
        cache = self.get_text(f"/link/ko/{gid}")
        kos = []
        for line in cache.data.splitlines():
            if "\t" not in line:
                continue
            _, ko = line.split("\t", 1)
            ko = ko.replace("ko:", "").strip()
            if ko:
                kos.append(ko)
        return kos
