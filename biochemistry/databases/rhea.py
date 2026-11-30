"""Rhea adapter.

The legacy Rhea REST API is gone (410/404).  This adapter uses the working
SPARQL endpoint plus the curated TSV releases on the ExPASy FTP server.

Rhea LR/RL/BI annotations describe the direction of a reaction *equation*.
They are stored in EquationDirection and are never used as physiological
flux direction.
"""
from __future__ import annotations

import csv
import io
import re
from typing import Any, Dict, List, Optional

from ..models import (
    EquationDirection,
    Provenance,
    SOURCE_CAPABILITIES,
    SourceName,
)
from .base import CacheResult, SourceAdapter

FTP_BASE = "https://ftp.expasy.org/databases/rhea/tsv/"
_TSV_TTL = 7 * 86400
# Versioned derived index.  It is stored in the same SQLite cache as raw
# source records; a failed rebuild keeps the previous row via cached().
_CHEBI_INDEX_KEY = "chebi-index:v1:rhea-chebi-smiles+chebiId_name"
_CHEBI_INDEX_TTL = 30 * 86400


class RheaAdapter(SourceAdapter):
    name = SourceName.RHEA
    base_url = "https://sparql.rhea-db.org"
    capabilities = SOURCE_CAPABILITIES[SourceName.RHEA]
    default_ttl = 86400

    def _provenance(
        self,
        record_id: str,
        field: str,
        claim: str,
        cache: CacheResult,
        url: Optional[str] = None,
        raw: Optional[str] = None,
        limitations: Optional[List[str]] = None,
    ) -> Provenance:
        return Provenance(
            source=self.name,
            record_id=record_id,
            url=url or f"https://www.rhea-db.org/rhea/{record_id}",
            field=field,
            claim=claim,
            method="Rhea SPARQL query" if field.startswith("sparql") else "Rhea curated TSV",
            retrieved_at=cache.retrieved_at,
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

    def _tsv_with_cache(
        self, filename: str, header: bool = True
    ) -> tuple[List[List[str]], CacheResult]:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+\.tsv", filename):
            raise ValueError("invalid Rhea TSV filename")

        def fetch() -> str:
            response = self._client.get(FTP_BASE + filename)
            response.raise_for_status()
            return response.text

        cache = self.cached("tsv:" + filename, fetch, _TSV_TTL)
        rows = list(csv.reader(io.StringIO(cache.data), delimiter="\t"))
        if header and rows:
            return rows[1:], cache
        return rows, cache

    def _tsv(self, filename: str, header: bool = True) -> List[List[str]]:
        return self._tsv_with_cache(filename, header)[0]

    @staticmethod
    def _normalise_id(rhea_id: str) -> str:
        digits = re.sub(r"\D", "", rhea_id)
        if not digits:
            raise ValueError("invalid Rhea identifier")
        return digits

    def get_reaction(self, rhea_id: str) -> Dict[str, Any]:
        identifier = self._normalise_id(rhea_id)
        query = (
            "PREFIX rh: <http://rdf.rhea-db.org/> "
            f"SELECT ?p ?o WHERE {{ rh:{identifier} ?p ?o }} LIMIT 50"
        )
        cache = self.get_json(
            "/sparql",
            {"query": query, "format": "application/sparql-results+json"},
        )
        values: Dict[str, List[str]] = {}
        for binding in cache.data.get("results", {}).get("bindings", []):
            predicate = binding.get("p", {}).get("value", "").rsplit("/", 1)[-1]
            values.setdefault(predicate, []).append(
                binding.get("o", {}).get("value", "")
            )

        accession = (values.get("accession") or [f"RHEA:{identifier}"])[0]
        return self._meta(
            {
                "id": accession,
                "accession": accession,
                "equation": (values.get("equation") or [None])[0],
                "status": (values.get("status") or [None])[0],
                "citations": values.get("citation", []),
                "directional_ids": [
                    uri.rsplit("/", 1)[-1]
                    for uri in values.get("directionalReaction", [])
                ],
                "bidirectional_ids": [
                    uri.rsplit("/", 1)[-1]
                    for uri in values.get("bidirectionalReaction", [])
                ],
                "url": f"https://www.rhea-db.org/rhea/{identifier}",
                "provenance": [
                    self._provenance(
                        accession,
                        "sparql:equation/status/citation",
                        f"Rhea {accession}: {(values.get('equation') or [''])[0]}",
                        cache,
                        limitations=[
                            "the '=' / LR / RL / BI notation describes equation "
                            "direction, not physiological metabolic flux"
                        ],
                    )
                ],
            },
            cache,
        )

    def reaction_ec(self, rhea_id: str) -> List[Dict[str, Any]]:
        identifier = self._normalise_id(rhea_id)
        result = []
        for row in self._tsv("rhea2ec.tsv"):
            if row and row[0] == identifier and len(row) >= 4:
                result.append(
                    {
                        "rhea_id": identifier,
                        "ec_number": row[3],
                        "direction_code": row[1],
                        "master_id": row[2],
                        "source_field": "rhea2ec.tsv",
                    }
                )
        return result

    def master_id(self, rhea_id: str) -> str:
        """Resolve LR/RL/BI variants to their master reaction identifier."""

        identifier = self._normalise_id(rhea_id)
        for row in self._tsv("rhea-directions.tsv"):
            if identifier in row[:4]:
                return row[0]
        return identifier

    def participants(self, rhea_id: str) -> List[Dict[str, Any]]:
        """Curated Rhea participants with formula, charge and role."""

        master = self.master_id(rhea_id)
        query = (
            "PREFIX rh: <http://rdf.rhea-db.org/> "
            "SELECT ?side ?compound ?accession ?name ?formula ?charge ?coefficient "
            "WHERE { "
            f"{{ rh:{master} rh:side ?side }} UNION "
            f"{{ rh:{master} rh:substratesOrProducts ?side }} . "
            "?side rh:contains ?participant . "
            "?participant rh:compound ?compound . "
            "OPTIONAL { ?compound rh:accession ?accession } "
            "OPTIONAL { ?compound rh:name ?name } "
            "OPTIONAL { ?compound rh:formula ?formula } "
            "OPTIONAL { ?compound rh:charge ?charge } "
            "OPTIONAL { ?participant rh:coefficient ?coefficient } "
            "} LIMIT 200"
        )
        cache = self.get_json(
            "/sparql",
            {"query": query, "format": "application/sparql-results+json"},
        )
        result = []
        for binding in cache.data.get("results", {}).get("bindings", []):
            values = {key: value.get("value") for key, value in binding.items()}
            side_uri = values.get("side") or ""
            compound_uri = values.get("compound") or ""
            raw_coefficient = values.get("coefficient")
            coefficient = 1.0
            if raw_coefficient:
                try:
                    coefficient = float(raw_coefficient)
                except ValueError:
                    coefficient = None
            result.append(
                {
                    "rhea_id": compound_uri.rsplit("/", 1)[-1],
                    "accession": values.get("accession"),
                    "name": values.get("name"),
                    "formula": values.get("formula"),
                    "charge": int(values["charge"])
                    if values.get("charge")
                    else None,
                    "coefficient": coefficient,
                    "role": "substrate" if side_uri.endswith("_L") else "product",
                    "source": "Rhea SPARQL",
                    "url": f"https://www.rhea-db.org/rhea/{master}",
                    "_retrieved_at": cache.retrieved_at,
                    "_stale": cache.stale,
                }
            )
        return result

    def direction(self, rhea_id: str) -> EquationDirection:
        """Equation direction annotation only -- not physiological flux.

        Rhea publishes master reactions plus LR/RL/BI variants in
        rhea-directions.tsv.  The master itself has no single direction.
        """

        identifier = self._normalise_id(rhea_id)
        variants = (
            EquationDirection.LEFT_TO_RIGHT,
            EquationDirection.RIGHT_TO_LEFT,
            EquationDirection.BIDIRECTIONAL,
        )
        for row in self._tsv("rhea-directions.tsv"):
            if not row or len(row) < 4:
                continue
            if row[0] == identifier:
                return EquationDirection.UNKNOWN  # master reaction
            for column, label in enumerate(variants, start=1):
                if row[column] == identifier:
                    return label
        # Legacy DIRECTION column, retained only when explicitly populated.
        entries = self.reaction_ec(identifier)
        if entries:
            return {
                "LR": EquationDirection.LEFT_TO_RIGHT,
                "RL": EquationDirection.RIGHT_TO_LEFT,
                "BI": EquationDirection.BIDIRECTIONAL,
            }.get(entries[0]["direction_code"], EquationDirection.UNKNOWN)
        return EquationDirection.UNKNOWN

    def direction_evidence(self, rhea_id: str) -> Optional[Provenance]:
        """Provenance for an equation-direction annotation, if any."""

        direction = self.direction(rhea_id)
        if direction is EquationDirection.UNKNOWN:
            return None
        _, cache = self._tsv_with_cache("rhea-directions.tsv")
        identifier = self._normalise_id(rhea_id)
        return self._provenance(
            identifier,
            "rhea-directions.tsv",
            f"Rhea equation variant {identifier} is annotated {direction.value}",
            cache,
            limitations=[
                "equation direction only; no physiological flux direction "
                "is implied"
            ],
        )

    def direction_ids(self, master_id: str) -> Dict[str, str]:
        identifier = self._normalise_id(master_id)
        for row in self._tsv("rhea-directions.tsv"):
            if row and row[0] == identifier and len(row) >= 4:
                return {"LR": row[1], "RL": row[2], "BI": row[3]}
        return {}

    @staticmethod
    def _normalise_name(name: str) -> str:
        return re.sub(r"\s+", " ", name.strip().lower())

    def _chebi_index(self) -> tuple[Dict[str, Any], Any]:
        """Build once and store the derived ChEBI/Rhea lookup index in SQLite."""

        def compute() -> Dict[str, Any]:
            from rdkit import Chem, RDLogger

            smiles_map: Dict[str, str] = {}
            name_map: Dict[str, str] = {}
            by_name: Dict[str, List[str]] = {}
            by_inchikey: Dict[str, List[Dict[str, str]]] = {}
            formula_map: Dict[str, str] = {}

            RDLogger.DisableLog("rdApp.*")
            try:
                for row in self._tsv("rhea-chebi-smiles.tsv", header=False):
                    if len(row) < 2 or not row[0] or not row[1]:
                        continue
                    smiles_map[row[0]] = row[1]
                    mol = Chem.MolFromSmiles(row[1])
                    if mol is None:
                        continue
                    from rdkit.Chem import rdMolDescriptors

                    formula_map[row[0]] = rdMolDescriptors.CalcMolFormula(mol)
                    key = Chem.MolToInchiKey(mol)
                    if not key:
                        continue
                    hits = by_inchikey.setdefault(key, [])
                    if all(item["chebi_id"] != row[0] for item in hits):
                        hits.append({"chebi_id": row[0], "smiles": row[1]})
                for row in self._tsv("chebiId_name.tsv", header=False):
                    if len(row) < 2 or not row[0]:
                        continue
                    identifier = row[0]
                    name = row[1].strip()
                    name_map[identifier] = name
                    key = self._normalise_name(name)
                    if not key:
                        continue
                    ids = by_name.setdefault(key, [])
                    if identifier not in ids:
                        ids.append(identifier)
            finally:
                RDLogger.EnableLog("rdApp.*")

            return {
                "index_version": _CHEBI_INDEX_KEY,
                "source_files": ["rhea-chebi-smiles.tsv", "chebiId_name.tsv"],
                "smiles": smiles_map,
                "names": name_map,
                "by_name": by_name,
                "by_inchikey": by_inchikey,
                "formula": formula_map,
            }

        cache = self.cached(_CHEBI_INDEX_KEY, compute, _CHEBI_INDEX_TTL)
        return cache.data, cache

    def chebi_smiles(self, chebi_id: str) -> Optional[str]:
        wanted = chebi_id if chebi_id.startswith("CHEBI:") else "CHEBI:" + chebi_id
        index, _ = self._chebi_index()
        return index["smiles"].get(wanted)

    def chebi_name(self, chebi_id: str) -> Optional[str]:
        wanted = chebi_id if chebi_id.startswith("CHEBI:") else "CHEBI:" + chebi_id
        index, _ = self._chebi_index()
        return index["names"].get(wanted)

    def chebi_formula(self, chebi_id: str) -> Optional[str]:
        """RDKit formula computed from the curated Rhea-ChEBI SMILES mapping."""

        wanted = chebi_id if chebi_id.startswith("CHEBI:") else "CHEBI:" + chebi_id
        index, _ = self._chebi_index()
        return index["formula"].get(wanted)

    def find_chebi_by_name(self, name: str) -> List[Dict[str, str]]:
        needle = self._normalise_name(name)
        if not needle:
            return []
        index, _ = self._chebi_index()
        hits: List[Dict[str, str]] = []
        for normalised, identifiers in index["by_name"].items():
            if needle not in normalised:
                continue
            for identifier in identifiers:
                hits.append({"chebi_id": identifier, "name": index["names"][identifier]})
        # Prefer exact entity names over derivatives that merely contain it.
        from ..structures import name_rank

        hits.sort(key=lambda hit: name_rank(hit["name"], name))
        return hits[:10]

    def match_chebi_by_inchikey(self, inchikey: str) -> List[Dict[str, str]]:
        """Fast lookup in the persistent InChIKey index (no per-request RDKit)."""

        index, cache = self._chebi_index()
        return [
            {
                **hit,
                "_retrieved_at": cache.retrieved_at,
                "_stale": cache.stale,
            }
            for hit in index["by_inchikey"].get(inchikey, [])[:10]
        ]
