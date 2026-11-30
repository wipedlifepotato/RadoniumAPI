"""Structure identification with RDKit.

InChIKey or canonical-SMILES equality is reported as IDENTIFIED -- it is a
structure-identity result and is never used as evidence for a biochemical
claim.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Optional

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from .models import (
    Capability,
    CompoundHit,
    EvidenceStatus,
    IdentifiedCompound,
    Provenance,
    SourceName,
    utcnow,
)


def describe_mol(mol: Chem.Mol) -> Dict[str, Any]:
    return {
        "canonical_smiles": Chem.MolToSmiles(mol),
        "inchikey": Chem.MolToInchiKey(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(Descriptors.MolWt(mol), 4),
    }


def name_rank(name: str, query: str) -> tuple:
    """Rank a database name against a query without inventing identity."""

    needle = query.strip().lower()
    normalised = name.strip().rstrip(";").lower()
    tokens = {token.strip(";.,") for token in normalised.split()}
    base = re.sub(r"^(?:alpha-|beta-)?(?:d|l)-", "", normalised)
    if normalised == needle:
        score = 0
    elif base == needle:
        score = 1
    elif needle in tokens and len(normalised) <= len(needle) + 5:
        score = 2
    elif needle in tokens:
        score = 3
    elif needle in normalised:
        score = 4
    else:
        score = 5
    return (score, len(normalised))


def looks_like_smiles(text: str) -> bool:
    if any(char in text for char in "=#()[]0123456789"):
        return True
    if len(text) <= 3 and text.lower() in {
        "o", "c", "n", "s", "p", "f", "i", "b", "cl", "br"
    }:
        return True
    return False


def identify(query: str, adapters: Dict[str, Any]) -> IdentifiedCompound:
    """Identify a compound from SMILES or a name using real source records."""

    query = query.strip()
    if not query:
        raise ValueError("empty compound query")

    rhea = adapters.get("Rhea")
    kegg = adapters.get("KEGG")
    limitations: List[str] = []

    mol: Optional[Chem.Mol] = None
    query_kind = "smiles" if looks_like_smiles(query) else "name"
    name_hits: List[Dict[str, str]] = []
    candidates: List[Dict[str, Any]] = []
    ambiguous = False

    if query_kind == "smiles":
        mol = Chem.MolFromSmiles(query)
        if mol is None:
            raise ValueError(f"invalid SMILES: {query}")
    else:
        if rhea is not None and rhea.supports(Capability.COMPOUNDS):
            try:
                name_hits = rhea.find_chebi_by_name(query)
            except Exception as exc:
                limitations.append(f"ChEBI name lookup unavailable: {exc}")
        for candidate in name_hits:
            smiles = rhea.chebi_smiles(candidate["chebi_id"])
            candidate_info: Dict[str, Any] = {
                "chebi_id": candidate["chebi_id"],
                "name": candidate["name"],
                "match_method": "curated name lookup (chebiId_name.tsv)",
                "name_rank": name_rank(candidate["name"], query),
                "smiles": smiles,
                "inchikey": None,
                "status": "NAME_MATCH",
            }
            if smiles:
                parsed = Chem.MolFromSmiles(smiles)
                if parsed is not None:
                    candidate_info["inchikey"] = Chem.MolToInchiKey(parsed)
                    candidate_info["status"] = "STRUCTURE_MATCH"
            candidates.append(candidate_info)

        distinct_keys = {
            item["inchikey"] for item in candidates if item["inchikey"]
        }
        if len(distinct_keys) > 1:
            ambiguous = True
            limitations.append(
                "name query matched several distinct structures; no single "
                "structure was selected automatically"
            )
        elif distinct_keys:
            chosen = next(item for item in candidates if item["inchikey"])
            mol = Chem.MolFromSmiles(chosen["smiles"])
        if mol is None and not ambiguous:
            limitations.append(
                "no ChEBI structure with a matching name could be parsed; "
                "only name-level database hits are reported"
            )

    hits: List[CompoundHit] = []
    identity = describe_mol(mol) if mol is not None else {}

    # Structural identity: InChIKey equality against a ChEBI SMILES record
    # distributed by the Rhea TSV mapping.
    if mol is not None and rhea is not None and rhea.supports(Capability.COMPOUNDS):
        try:
            matches = rhea.match_chebi_by_inchikey(identity["inchikey"])
        except Exception as exc:
            matches = []
            limitations.append(f"InChIKey structure lookup unavailable: {exc}")
        for match in matches[:10]:
            retrieved = match.get("_retrieved_at") or utcnow()
            provenance = Provenance(
                source=SourceName.RHEA,
                record_id=match["chebi_id"],
                url=(
                    "https://www.ebi.ac.uk/chebi/searchId.do?chebiId="
                    + match["chebi_id"]
                ),
                field="rhea-chebi-smiles.tsv",
                claim=(
                    f"InChIKey {identity['inchikey']} equals the InChIKey of the "
                    f"curated SMILES for {match['chebi_id']}"
                ),
                method="InChIKey equality with ChEBI SMILES from Rhea mapping",
                retrieved_at=retrieved,
                limitations=(
                    ["served from stale cache"] if match.get("_stale") else []
                ),
            )
            hits.append(
                CompoundHit(
                    source=SourceName.RHEA,
                    record_id=match["chebi_id"],
                    name=rhea.chebi_name(match["chebi_id"]) or match["chebi_id"],
                    url=provenance.url,
                    smiles=match["smiles"],
                    inchikey=identity["inchikey"],
                    match_method="InChIKey equality",
                    identification_status=EvidenceStatus.IDENTIFIED,
                    provenance=[provenance],
                    limitations=[
                        "structure identity only; no biochemical claim follows"
                    ],
                )
            )

    # Name-level hits are explicitly NOT structure identification.
    for candidate in name_hits[:10]:
        if any(
            hit.record_id == candidate["chebi_id"]
            and hit.identification_status is EvidenceStatus.IDENTIFIED
            for hit in hits
        ):
            continue
        hits.append(
            CompoundHit(
                source=SourceName.RHEA,
                record_id=candidate["chebi_id"],
                name=candidate["name"],
                url=(
                    "https://www.ebi.ac.uk/chebi/searchId.do?chebiId="
                    + candidate["chebi_id"]
                ),
                match_method="curated name lookup (chebiId_name.tsv)",
                identification_status=EvidenceStatus.UNKNOWN,
                provenance=[
                    Provenance(
                        source=SourceName.RHEA,
                        record_id=candidate["chebi_id"],
                        url=(
                            "https://www.ebi.ac.uk/chebi/searchId.do?chebiId="
                            + candidate["chebi_id"]
                        ),
                        field="chebiId_name.tsv",
                        claim=f"Name '{query}' matches {candidate['chebi_id']}",
                        method="curated TSV name lookup",
                        retrieved_at=utcnow(),
                        limitations=["name match is not structure identity"],
                    )
                ],
                limitations=["name match is not structure identity"],
            )
        )

    if query_kind == "name" and kegg is not None and kegg.supports(Capability.COMPOUNDS):
        try:
            needle = query.lower()
            kegg_hits = sorted(
                kegg.find_compound(query), key=lambda item: name_rank(item["name"], query)
            )
            for hit in kegg_hits[:10]:
                hits.append(
                    CompoundHit(
                        source=SourceName.KEGG,
                        record_id=hit["id"],
                        name=hit["name"],
                        url=hit["url"],
                        match_method="KEGG name search",
                        identification_status=EvidenceStatus.UNKNOWN,
                        provenance=[
                            Provenance(
                                source=SourceName.KEGG,
                                record_id=hit["id"],
                                url=hit["url"],
                                field="find/compound",
                                claim=(
                                    hit["find_provenance"].claim
                                    if hasattr(hit.get("find_provenance"), "claim")
                                    else f"Name search returned {hit['id']}"
                                ),
                                method="KEGG REST name search",
                                retrieved_at=hit.get("_retrieved_at") or utcnow(),
                                limitations=[
                                    "KEGG REST compound entries do not expose a "
                                    "structure for direct InChIKey comparison"
                                ],
                            )
                        ],
                        limitations=["name match is not structure identity"],
                    )
                )
        except Exception as exc:
            limitations.append(f"KEGG compound search unavailable: {exc}")

    return IdentifiedCompound(
        query=query,
        query_kind=query_kind,
        hits=hits,
        ambiguous=ambiguous,
        candidates=candidates,
        limitations=limitations,
        **identity,
    )
