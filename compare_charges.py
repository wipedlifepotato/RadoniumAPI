import math
from rdkit import Chem
from rdkit.Chem import AllChem

FACTOR = 4.803

MOLECULES = {
    "Water": "O",
    "Acetonitrile": "CC#N",
    "Ethanol": "CCO",
    "Acetone": "CC(=O)C",
    "Nitromethane": "C[N+](=O)[O-]",
    "Chloroform": "ClC(Cl)Cl",
}

def dipole(mol, conf_id, charges):
    conf = mol.GetConformer(conf_id)
    vector = [0.0, 0.0, 0.0]

    for i, q in enumerate(charges):
        p = conf.GetAtomPosition(i)
        vector[0] += q * p.x
        vector[1] += q * p.y
        vector[2] += q * p.z

    return math.sqrt(sum(x*x for x in vector)) * FACTOR

def run(name, smiles):
    print("\n" + "=" * 75)
    print(name)
    print("=" * 75)

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))

    if not AllChem.MMFFHasAllMoleculeParams(mol):
        print("MMFF parameters unavailable")
        return

    props = AllChem.MMFFGetMoleculeProperties(mol)

    AllChem.ComputeGasteigerCharges(mol)

    gasteiger = [
        float(atom.GetProp("_GasteigerCharge"))
        for atom in mol.GetAtoms()
    ]

    mmff = [
        props.GetMMFFPartialCharge(i)
        for i in range(mol.GetNumAtoms())
    ]

    print("Gasteiger total charge:", sum(gasteiger))
    print("MMFF total charge:", sum(mmff))

    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1

    ids = list(
        AllChem.EmbedMultipleConfs(
            mol, numConfs=10, params=params
        )
    )

    if not ids:
        print("Embedding failed")
        return

    values_g = []
    values_m = []

    for cid in ids:
        ff = AllChem.MMFFGetMoleculeForceField(
            mol, props, confId=cid
        )
        status = ff.Minimize()

        if status != 0:
            print("Optimization warning:", cid, status)

        mu_g = dipole(mol, cid, gasteiger)
        mu_m = dipole(mol, cid, mmff)

        values_g.append(mu_g)
        values_m.append(mu_m)

        print(
            f"Conformer {cid:2d}: "
            f"Gasteiger={mu_g:8.4f} D | "
            f"MMFF={mu_m:8.4f} D"
        )

    print("\nRESULTS")
    print("Gasteiger mean:", sum(values_g) / len(values_g), "D")
    print("MMFF mean:     ", sum(values_m) / len(values_m), "D")

    print(
        "Gasteiger range:",
        min(values_g), "-", max(values_g)
    )
    print(
        "MMFF range:    ",
        min(values_m), "-", max(values_m)
    )

for name, smiles in MOLECULES.items():
    try:
        run(name, smiles)
    except Exception as e:
        print(name, type(e).__name__, str(e))
