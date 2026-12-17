"""
Prochirality analysis (pro-R/pro-S centers and Re/Si trigonal faces).

This module is intentionally explicit about limitations:
- Assignments rely on RDKit CIP ranking/labeling and on a generated 3D conformer
  used for local geometry/orientation.
- Results are for a single input structure (no reaction/pathway context).
- Ambiguous or unsupported cases return "undetermined" with a reason.
"""

from __future__ import annotations

from typing import Any

from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler


def _safe_int(value: Any) -> int | None:
    try:
        return int(value)
    except Exception:
        return None


def _cip_rank(atom: Chem.Atom) -> int | None:
    if atom.HasProp("_CIPRank"):
        return _safe_int(atom.GetProp("_CIPRank"))
    return None


def _embed_3d(mol: Chem.Mol) -> tuple[Chem.Mol | None, str | None]:
    """Return an H-explicit copy embedded in 3D, or (None, reason)."""
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xC0FFEE
    try:
        res = AllChem.EmbedMolecule(mol_h, params)
    except Exception:
        res = -1
    if res != 0:
        try:
            res2 = AllChem.EmbedMolecule(mol_h, randomSeed=0xC0FFEE)
        except Exception:
            res2 = -1
        if res2 != 0:
            return None, "3d_embedding_failed"
    try:
        AllChem.MMFFOptimizeMolecule(mol_h, maxIters=200)
    except Exception:
        # optimization is best-effort; unoptimized conformer is still usable
        pass
    return mol_h, None


def _assign_cip(mol: Chem.Mol) -> None:
    """Assign stereochemistry/CIP labels. Prefers 3D when a conformer exists."""
    try:
        if mol.GetNumConformers() > 0:
            Chem.AssignStereochemistryFrom3D(mol)
        else:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    except Exception:
        try:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        except Exception:
            pass
    try:
        rdCIPLabeler.AssignCIPLabels(mol)
    except Exception:
        pass


def _mol_cip_ranks(mol: Chem.Mol) -> dict[int, int]:
    """
    Return CIP ranks keyed by atom index.

    RDKit's _CIPRank is a global CIP ordering value (higher value = higher
    CIP priority among atoms in the molecule). We compute ranks on an H-explicit
    molecule when available so that hydrogen substituents get a rank too.
    """
    _assign_cip(mol)
    ranks: dict[int, int] = {}
    for atom in mol.GetAtoms():
        rank = _cip_rank(atom)
        if rank is not None:
            ranks[atom.GetIdx()] = rank
    return ranks


def _prochiral_sp3_centers(mol_3d: Chem.Mol | None) -> list[dict[str, Any]]:
    """Detect pro-R/pro-S centers by isotopic H-probe substitution."""
    results: list[dict[str, Any]] = []
    if mol_3d is None:
        return results

    # Work on the embedded 3D mol (has explicit H) so indices for H are valid.
    for atom in mol_3d.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        if atom.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        neighbors = list(atom.GetNeighbors())
        if len(neighbors) != 4:
            continue
        h_neighbors = [n for n in neighbors if n.GetAtomicNum() == 1]
        if len(h_neighbors) != 2:
            # MVP: only classic CH2 prochirality (two hydrogen substituents)
            continue

        probes: list[dict[str, Any]] = []
        for h_atom in h_neighbors:
            probe: dict[str, Any] = {
                "hydrogen_atom_index": h_atom.GetIdx(),
                "resulting_cip": None,
                "prochirality": "undetermined",
                "note": None,
            }
            rw = Chem.RWMol(mol_3d)
            probe_atom = rw.GetAtomWithIdx(h_atom.GetIdx())
            probe_atom.SetIsotope(2)  # D probe
            try:
                probe_mol = rw.GetMol()
                Chem.SanitizeMol(probe_mol)
            except Exception:
                probe["note"] = "probe_sanitize_failed"
                probes.append(probe)
                continue

            # Use 3D stereochemistry assignment from existing coordinates.
            try:
                if probe_mol.GetNumConformers() > 0:
                    Chem.AssignStereochemistryFrom3D(probe_mol)
                else:
                    Chem.AssignStereochemistry(probe_mol, cleanIt=True, force=True)
            except Exception:
                try:
                    Chem.AssignStereochemistry(probe_mol, cleanIt=True, force=True)
                except Exception:
                    pass

            try:
                rdCIPLabeler.AssignCIPLabels(probe_mol)
            except Exception:
                pass

            centers = []
            try:
                centers = Chem.FindMolChiralCenters(
                    probe_mol, includeUnassigned=False, useLegacyImplementation=False
                )
            except Exception:
                centers = []

            label = None
            for idx, cip in centers:
                if idx == atom.GetIdx():
                    label = cip
                    break
            probe["resulting_cip"] = label
            if label in ("R", "S"):
                probe["prochirality"] = f"pro-{label}"
            else:
                probe["note"] = "cip_not_assigned"
            probes.append(probe)

        # Determine if this is actually a prochiral center (the two probes yield opposite CIP)
        labels = [p["resulting_cip"] for p in probes]
        is_prochiral = (
            len(labels) == 2
            and labels[0] in ("R", "S")
            and labels[1] in ("R", "S")
            and labels[0] != labels[1]
        )
        reason = None
        if not is_prochiral:
            if labels[0] == labels[1] and labels[0] in ("R", "S"):
                reason = "equivalent_probe_results"
            elif any(p["resulting_cip"] is None for p in probes):
                reason = "cip_not_assigned"
            else:
                reason = "not_prochiral_by_probe"

        results.append(
            {
                "atom_index": atom.GetIdx(),
                "atom_symbol": atom.GetSymbol(),
                "hybridization": "SP3",
                "probe_hydrogens": probes,
                "is_prochiral": is_prochiral,
                "note": reason,
            }
        )

    return results


def _vec_sub(a, b):
    return (a.x - b.x, a.y - b.y, a.z - b.z)


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(a):
    return _dot(a, a) ** 0.5


def _scale(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def _add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _unit(a):
    n = _norm(a)
    if n < 1e-12:
        return None
    return (a[0] / n, a[1] / n, a[2] / n)


def _trigonal_re_si_faces(mol: Chem.Mol, mol_3d: Chem.Mol | None) -> list[dict[str, Any]]:
    """
    Detect trigonal prochiral faces (Re/Si) using CIP priority of the three
    substituents and local geometry.

    Chemical definition used as source of truth:
    - assign CIP priorities 1(high)..3(low) to the three substituents
    - view the trigonal center from one face
    - if 1->2->3 is clockwise, that face is Re; if counterclockwise, Si

    Implementation note:
    - CIP ranks are taken from a heavy-atom CIP labeling of the same molecule.
      Higher RDKit _CIPRank value means higher CIP priority.
    - The local face orientation is determined from 3D coordinates via the cross
      product of the priority-1 and priority-2 substituent vectors. For a
      trigonal planar center this yields a deterministic Re/Si side mapping for
      the generated conformer.
    """
    results: list[dict[str, Any]] = []
    if mol_3d is None:
        return results

    # Use ranks from the H-explicit embedded molecule (includes H ranks).
    ranks_by_idx = _mol_cip_ranks(mol_3d)
    conf = mol_3d.GetConformer()

    for atom in mol_3d.GetAtoms():
        # Trigonal center candidates: sp2 with 3 neighbors (includes one H in explicit-H mol)
        if atom.GetHybridization() != Chem.HybridizationType.SP2:
            continue
        nbrs = list(atom.GetNeighbors())
        if len(nbrs) != 3:
            continue

        subs = []
        missing_rank = False
        for n in nbrs:
            rank = ranks_by_idx.get(n.GetIdx())
            if rank is None:
                # Fallback: use heavy-atom rank for non-H, sentinel for H.
                if n.GetAtomicNum() == 1:
                    rank = -1
                else:
                    missing_rank = True
            pos = conf.GetAtomPosition(n.GetIdx())
            subs.append(
                {
                    "atom_index": n.GetIdx(),
                    "symbol": n.GetSymbol(),
                    "cip_rank": rank,
                    "position": (pos.x, pos.y, pos.z),
                }
            )

        ranks = [s["cip_rank"] for s in subs]
        unique_ranks = {r for r in ranks if r is not None}
        if missing_rank or len(unique_ranks) != 3:
            results.append(
                {
                    "atom_index": atom.GetIdx(),
                    "atom_symbol": atom.GetSymbol(),
                    "geometry": "trigonal_planar",
                    "substituents": [
                        {"atom_index": s["atom_index"], "symbol": s["symbol"], "cip_rank": s["cip_rank"]}
                        for s in subs
                    ],
                    "re_face": None,
                    "si_face": None,
                    "is_prochiral": False,
                    "note": "cip_ranks_not_distinct" if not missing_rank else "cip_rank_missing",
                }
            )
            continue

        # Sort by CIP rank descending (higher rank value = higher CIP priority).
        ordered = sorted(subs, key=lambda s: s["cip_rank"], reverse=True)
        center_pos = conf.GetAtomPosition(atom.GetIdx())
        c = (center_pos.x, center_pos.y, center_pos.z)

        v1 = (ordered[0]["position"][0] - c[0], ordered[0]["position"][1] - c[1], ordered[0]["position"][2] - c[2])
        v2 = (ordered[1]["position"][0] - c[0], ordered[1]["position"][1] - c[1], ordered[1]["position"][2] - c[2])
        v3 = (ordered[2]["position"][0] - c[0], ordered[2]["position"][1] - c[1], ordered[2]["position"][2] - c[2])

        normal = _cross(v1, v2)
        n_unit = _unit(normal)
        if n_unit is None:
            results.append(
                {
                    "atom_index": atom.GetIdx(),
                    "atom_symbol": atom.GetSymbol(),
                    "geometry": "trigonal_planar",
                    "substituents": [
                        {"atom_index": s["atom_index"], "symbol": s["symbol"], "cip_rank": s["cip_rank"]}
                        for s in ordered
                    ],
                    "priority_order_atom_indices": [s["atom_index"] for s in ordered],
                    "re_face": None,
                    "si_face": None,
                    "is_prochiral": False,
                    "note": "degenerate_geometry",
                }
            )
            continue

        # Orientation rule:
        # n = v1 x v2. For an observer on the +n side looking toward the center,
        # the view direction is -n, so dot(n, view) = -|n|^2 < 0 => 1->2 appears
        # clockwise. For a trigonal planar center v3 lies in the same plane, so
        # the cyclic sense 1->2->3 is the same as 1->2: clockwise => Re face.
        # Therefore +n side is Re, -n side is Si. This is computed from the
        # actual 3D coordinates of the current conformer (not a fixed assumption).
        triple = _dot(normal, v3)  # ~0 for planar trigonal center; kept as a diagnostic
        plus_normal_side = "Re"
        minus_normal_side = "Si"

        # Build face point descriptions (small offset along normal from center) for UI/model mapping.
        offset = 0.75
        p_plus = _add(c, _scale(n_unit, offset))
        p_minus = _add(c, _scale(n_unit, -offset))

        results.append(
            {
                "atom_index": atom.GetIdx(),
                "atom_symbol": atom.GetSymbol(),
                "geometry": "trigonal_planar",
                "substituents": [
                    {
                        "atom_index": s["atom_index"],
                        "symbol": s["symbol"],
                        "cip_rank": s["cip_rank"],
                    }
                    for s in ordered
                ],
                "priority_order_atom_indices": [s["atom_index"] for s in ordered],
                "is_prochiral": True,
                "faces": {
                    "re": {
                        "definition": "Face from which substituent priorities 1->2->3 decrease clockwise.",
                        "model_normal_direction": "plus_normal",
                        "model_point": {
                            "x": round(p_plus[0], 4),
                            "y": round(p_plus[1], 4),
                            "z": round(p_plus[2], 4),
                        },
                    },
                    "si": {
                        "definition": "Face from which substituent priorities 1->2->3 decrease counterclockwise.",
                        "model_normal_direction": "minus_normal",
                        "model_point": {
                            "x": round(p_minus[0], 4),
                            "y": round(p_minus[1], 4),
                            "z": round(p_minus[2], 4),
                        },
                    },
                },
                "model_geometry": {
                    "normal_plus": {"x": round(n_unit[0], 4), "y": round(n_unit[1], 4), "z": round(n_unit[2], 4)},
                    "normal_minus": {"x": round(-n_unit[0], 4), "y": round(-n_unit[1], 4), "z": round(-n_unit[2], 4)},
                    "plus_normal_side": plus_normal_side,
                    "minus_normal_side": minus_normal_side,
                    "plane_triple_product": round(float(triple), 6),
                },
                "note": "Re/Si assigned from CIP priority order (1->2->3 clockwise = Re) using local 3D geometry of the generated conformer; model_normal_direction/model_point map that face to this conformer.",
            }
        )

    return results


def analyze_prochirality(smiles: str) -> dict[str, Any]:
    """Analyze prochirality for a SMILES string."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("Invalid SMILES string")

    mol_3d, embed_reason = _embed_3d(mol)

    # Chiral centers (existing info, useful context)
    try:
        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    except Exception:
        chiral_centers = []

    prochiral_centers: list[dict[str, Any]] = []
    trigonal_faces: list[dict[str, Any]] = []
    notes: list[str] = []

    if mol_3d is None:
        notes.append(f"3D embedding failed ({embed_reason}); prochirality analysis unavailable.")
    else:
        try:
            prochiral_centers = _prochiral_sp3_centers(mol_3d)
        except Exception as e:
            notes.append(f"prochiral_center_analysis_error: {e}")
        try:
            trigonal_faces = _trigonal_re_si_faces(mol, mol_3d)
        except Exception as e:
            notes.append(f"trigonal_face_analysis_error: {e}")

    prochiral_center_count = sum(1 for c in prochiral_centers if c.get("is_prochiral"))
    trigonal_face_count = sum(1 for c in trigonal_faces if c.get("is_prochiral"))

    return {
        "smiles": Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True),
        "input_smiles": smiles,
        "chiral_centers": chiral_centers,
        "chiral_centers_count": len(chiral_centers),
        "prochiral_centers": prochiral_centers,
        "prochiral_centers_count": prochiral_center_count,
        "trigonal_faces": trigonal_faces,
        "trigonal_faces_count": trigonal_face_count,
        "summary": {
            "chiral_centers": len(chiral_centers),
            "prochiral_sp3_centers": prochiral_center_count,
            "trigonal_prochiral_faces": trigonal_face_count,
        },
        "method": {
            "pro_r_pro_s": "For each sp3 atom with two hydrogen substituents, one H is isotopically substituted (D probe), stereochemistry is assigned from 3D, and CIP label (R/S) is read to infer pro-R/pro-S.",
            "re_si": "For each trigonal (sp2, degree 3) atom, CIP ranks of the three substituents are determined; Re/Si is defined by whether priorities 1->2->3 appear clockwise (Re) or counterclockwise (Si) when viewed from a face. A 3D conformer is used for local geometry and model-face mapping.",
            "3d_embedding": "RDKit ETKDGv3 with fixed randomSeed=0xC0FFEE; MMFF optimization when available.",
        },
        "limitations": [
            "Pro-R/pro-S detection currently covers sp3 centers with two hydrogen substituents (classical CH2 prochirality).",
            "Re/Si detection currently covers trigonal sp2 atoms with three substituents and distinct CIP ranks.",
            "Assignments depend on CIP ranking/labeling and local 3D geometry; ambiguous cases are reported as undetermined.",
            "Model-face normal directions refer to the generated 3D conformer coordinates, not an absolute physical orientation.",
            "Symmetry-equivalent but non-hydrogen substituents are not fully generalized in this MVP.",
        ],
        "notes": notes,
    }
