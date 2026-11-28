import math
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

MOLECULES = {
    "Water": "O",
    "Acetonitrile": "CC#N",
    "Ethanol": "CCO",
    "Acetone": "CC(=O)C",
    "Nitromethane": "C[N+](=O)[O-]",
}

FACTOR = 4.803
R = 0.00198720425864083  # kcal/(mol K)
T = 298.15

def diagnose(name, smiles):
    print("\n" + "=" * 80)
    print(name, smiles)
    print("=" * 80)

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))

    print("Formal molecular charge:", Chem.GetFormalCharge(mol))
    print("Atom charges:")

    AllChem.ComputeGasteigerCharges(mol)

    charges = []
    for atom in mol.GetAtoms():
        raw = atom.GetProp("_GasteigerCharge")
        q = float(raw)
        charges.append(q)
        print(
            f"  atom={atom.GetIdx():2d} "
            f"element={atom.GetSymbol():2s} "
            f"formal={atom.GetFormalCharge():2d} "
            f"Gasteiger={q:+.8f}"
        )

    print("Gasteiger total charge:", math.fsum(charges))

    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1

    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=10, params=params))

    if not ids:
        print("Embedding failed")
        return

    use_mmff = AllChem.MMFFHasAllMoleculeParams(mol)
    props = AllChem.MMFFGetMoleculeProperties(mol) if use_mmff else None

    energies = []
    vectors = []
    magnitudes = []

    for cid in ids:
        if use_mmff:
            ff = AllChem.MMFFGetMoleculeForceField(
                mol, props, confId=cid
            )
        else:
            ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)

        ff.Minimize()
        energy = ff.CalcEnergy()

        conf = mol.GetConformer(cid)
        vector = [0.0, 0.0, 0.0]

        for i, q in enumerate(charges):
            pos = conf.GetAtomPosition(i)
            vector[0] += q * pos.x
            vector[1] += q * pos.y
            vector[2] += q * pos.z

        magnitude = math.sqrt(sum(x*x for x in vector)) * FACTOR

        energies.append(energy)
        vectors.append(vector)
        magnitudes.append(magnitude)

        print(
            f"Conformer {cid:2d}: "
            f"E={energy:12.6f} kcal/mol "
            f"mu={magnitude:8.4f} D "
            f"vector=({vector[0]:+.5f}, "
            f"{vector[1]:+.5f}, {vector[2]:+.5f}) e*A"
        )

    # Boltzmann weights
    emin = min(energies)
    raw_weights = [
        math.exp(-(e - emin) / (R * T))
        for e in energies
    ]
    total_weight = sum(raw_weights)
    weights = [w / total_weight for w in raw_weights]

    mean_magnitude = sum(
        w * m for w, m in zip(weights, magnitudes)
    )

    print("\nBoltzmann-weighted mean magnitude:", mean_magnitude, "D")

    # Align conformers before vector averaging
    if len(ids) > 1:
        rdMolAlign.AlignMolConformers(mol)

    avg_vector = [0.0, 0.0, 0.0]

    for cid, weight in zip(ids, weights):
        conf = mol.GetConformer(cid)

        for i, q in enumerate(charges):
            pos = conf.GetAtomPosition(i)
            avg_vector[0] += weight * q * pos.x
            avg_vector[1] += weight * q * pos.y
            avg_vector[2] += weight * q * pos.z

    avg_vector_magnitude = (
        math.sqrt(sum(x*x for x in avg_vector)) * FACTOR
    )

    print("Weighted average vector:", avg_vector)
    print("Magnitude of average vector:", avg_vector_magnitude, "D")
    print("Mean individual magnitude:", mean_magnitude, "D")
    print(
        "Difference between averaging methods:",
        mean_magnitude - avg_vector_magnitude,
        "D"
    )

for name, smiles in MOLECULES.items():
    try:
        diagnose(name, smiles)
    except Exception as e:
        print(f"\nERROR in {name}: {type(e).__name__}: {e}")
