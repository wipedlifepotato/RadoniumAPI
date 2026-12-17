"""Pure-function regression checks for prochirality analysis.

These tests avoid FastAPI TestClient to keep them runnable in minimal envs.
"""

from __future__ import annotations

from rdkit import Chem
from rdkit.Chem import AllChem

from prochirality import analyze_prochirality, _embed_3d, _trigonal_re_si_faces


def _summary(smiles: str):
    r = analyze_prochirality(smiles)
    centers = []
    for c in r["prochiral_centers"]:
        if c.get("is_prochiral"):
            centers.append(tuple(sorted(p["prochirality"] for p in c["probe_hydrogens"])))
    faces = []
    for f in r["trigonal_faces"]:
        if f.get("is_prochiral"):
            subs = tuple((s["symbol"], int(s["cip_rank"])) for s in f["substituents"])
            # Chemical face labels exist by definition; mapping is geometric.
            faces.append(
                {
                    "atom_symbol": f["atom_symbol"],
                    "priority_substituents": subs,
                    "plus": f["model_geometry"]["plus_normal_side"],
                    "minus": f["model_geometry"]["minus_normal_side"],
                }
            )
    return r, centers, faces


def test_smiles_permutation_does_not_change_chemical_result():
    cases = [
        ["CCO", "OCC", "C(C)O"],
        ["CCC(=O)C", "CC(=O)CC", "C(=O)(CC)C", "O=C(CC)C"],
        ["CC=O", "O=CC", "C(C)=O"],
        ["O=Cc1ccccc1", "c1ccc(cc1)C=O"],
    ]
    for smis in cases:
        baseline = None
        for smi in smis:
            r, centers, faces = _summary(smi)
            # Compare chemical outcome (counts + assignments + priority identities), not atom indices.
            chem = (
                r["summary"]["prochiral_sp3_centers"],
                r["summary"]["trigonal_prochiral_faces"],
                tuple(sorted(centers)),
                tuple(sorted((f["atom_symbol"], f["priority_substituents"]) for f in faces)),
            )
            if baseline is None:
                baseline = chem
            else:
                assert chem == baseline


def test_symmetric_substituents_do_not_get_false_prochirality():
    # No prochiral trigonal faces
    for smi in ["CC(=O)C", "C=O", "O=C(O)O", "CC(C)=C(C)C", "FC(F)=C(F)F"]:
        r = analyze_prochirality(smi)
        assert r["summary"]["trigonal_prochiral_faces"] == 0

    # Propane middle carbon: two H but also two identical CH3 groups => not prochiral
    r = analyze_prochirality("CCC")
    assert r["summary"]["prochiral_sp3_centers"] == 0


def test_pro_r_pro_s_invariant_under_smiles_atom_order():
    for smi in ["CCO", "OCC", "C(C)O", "CCC(O)CC", "OC(CC)CC"]:
        r = analyze_prochirality(smi)
        centers = [c for c in r["prochiral_centers"] if c.get("is_prochiral")]
        assert len(centers) >= 1
        for c in centers:
            labels = sorted(p["prochirality"] for p in c["probe_hydrogens"])
            assert labels == ["pro-R", "pro-S"]


def test_mirror_reflection_keeps_chemical_face_mapping_consistent_for_model():
    # Chemical definition is the same (Re/Si names). The model mapping is computed
    # from the actual 3D coordinates of the given conformer. For a mirrored
    # coordinate set, the geometric normal (v1 x v2) is mirrored as well, so the
    # side labeled Re/Si by the CIP rule is mapped to the corresponding mirrored
    # model point. We verify the mapping is recomputed (not stale) and internally
    # consistent with the mirrored geometry.
    mol = Chem.MolFromSmiles("CCC(=O)C")
    mol_h, reason = _embed_3d(mol)
    assert reason is None
    faces = [f for f in _trigonal_re_si_faces(mol, mol_h) if f.get("is_prochiral")]
    carbonyl = [f for f in faces if f["atom_symbol"] == "C" and any(s["symbol"] == "O" for s in f["substituents"])]
    assert len(carbonyl) == 1
    f = carbonyl[0]

    conf = mol_h.GetConformer()
    for i in range(mol_h.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (-p.x, -p.y, -p.z))

    faces2 = [x for x in _trigonal_re_si_faces(mol, mol_h) if x.get("is_prochiral")]
    carbonyl2 = [x for x in faces2 if x["atom_symbol"] == "C" and any(s["symbol"] == "O" for s in x["substituents"])]
    assert len(carbonyl2) == 1
    f2 = carbonyl2[0]

    # Same chemical labels/definitions exist.
    assert f2["faces"]["re"]["definition"] == f["faces"]["re"]["definition"]
    assert f2["faces"]["si"]["definition"] == f["faces"]["si"]["definition"]

    # Mapping is recomputed for the mirrored conformer and remains self-consistent.
    assert f2["model_geometry"]["plus_normal_side"] in ("Re", "Si")
    assert f2["model_geometry"]["minus_normal_side"] in ("Re", "Si")
    assert f2["model_geometry"]["plus_normal_side"] != f2["model_geometry"]["minus_normal_side"]
    assert f2["faces"]["re"]["model_normal_direction"] == (
        "plus_normal" if f2["model_geometry"]["plus_normal_side"] == "Re" else "minus_normal"
    )
    assert f2["faces"]["si"]["model_normal_direction"] == (
        "plus_normal" if f2["model_geometry"]["plus_normal_side"] == "Si" else "minus_normal"
    )

    # The reported model points are the mirrored normal offsets (i.e. derived from
    # this conformer's coordinates), not stale points from the original conformer.
    orig_re = f["faces"]["re"]["model_point"]
    orig_si = f["faces"]["si"]["model_point"]
    stale_re = {"x": round(-orig_re["x"], 4), "y": round(-orig_re["y"], 4), "z": round(-orig_re["z"], 4)}
    stale_si = {"x": round(-orig_si["x"], 4), "y": round(-orig_si["y"], 4), "z": round(-orig_si["z"], 4)}
    # For this mirrored case the actual mapped point differs from a naive mirror
    # because the normal is recomputed from mirrored geometry; ensure not stale.
    assert f2["faces"]["re"]["model_point"] != stale_re
    assert f2["faces"]["si"]["model_point"] != stale_si


def test_different_seeds_keep_re_si_definition_and_consistent_mapping():
    # The chemical Re/Si definition is invariant. The computed model mapping is
    # derived from each conformer's geometry, so it must remain self-consistent.
    mol = Chem.MolFromSmiles("CCC(=O)C")
    for seed in [0xC0FFEE, 1, 7, 42, 999, 12345]:
        mol_h = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        res = AllChem.EmbedMolecule(mol_h, params)
        if res != 0:
            AllChem.EmbedMolecule(mol_h, randomSeed=seed)
        try:
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=200)
        except Exception:
            pass
        faces = [f for f in _trigonal_re_si_faces(mol, mol_h) if f.get("is_prochiral")]
        carbonyl = [f for f in faces if f["atom_symbol"] == "C" and any(s["symbol"] == "O" for s in f["substituents"])]
        assert len(carbonyl) == 1
        f = carbonyl[0]
        assert f["model_geometry"]["plus_normal_side"] in ("Re", "Si")
        assert f["model_geometry"]["minus_normal_side"] in ("Re", "Si")
        assert f["model_geometry"]["plus_normal_side"] != f["model_geometry"]["minus_normal_side"]
        # mapping and labels must agree
        assert f["faces"]["re"]["model_normal_direction"] == (
            "plus_normal" if f["model_geometry"]["plus_normal_side"] == "Re" else "minus_normal"
        )
        assert f["faces"]["si"]["model_normal_direction"] == (
            "plus_normal" if f["model_geometry"]["plus_normal_side"] == "Si" else "minus_normal"
        )


def test_cip_ranks_reflect_distal_difference_for_re_si():
    # Butanone: ethyl vs methyl are distinguished distally (not just local atom).
    r = analyze_prochirality("CCC(=O)C")
    faces = [f for f in r["trigonal_faces"] if f.get("is_prochiral")]
    carbonyl = [f for f in faces if any(s["symbol"] == "O" for s in f["substituents"])]
    assert len(carbonyl) == 1
    subs = carbonyl[0]["substituents"]
    # highest priority should be O, then ethyl-side carbon, then methyl carbon
    assert subs[0]["symbol"] == "O"
    assert subs[1]["symbol"] == "C"
    assert subs[2]["symbol"] == "C"
    assert subs[0]["cip_rank"] > subs[1]["cip_rank"] > subs[2]["cip_rank"]
