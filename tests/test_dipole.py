import math
import polarity

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

# Экспериментальные газофазные ориентиры, Debye.
# Значения приблизительные, предназначены для первичного сравнения.
MOLECULES = [
    ("CCl4",       "ClC(Cl)(Cl)Cl", 0.00, 0.05),
    ("CHCl3",      "ClC(Cl)Cl",     1.04, 0.10),
    ("CH2Cl2",     "ClCCl",         1.60, 0.12),
    ("Benzene",    "c1ccccc1",      0.00, 0.05),
    ("Water",      "O",             1.85, 0.10),
    ("Methanol",   "CO",            1.70, 0.15),
    ("Ethanol",    "CCO",           1.69, 0.15),
    ("Acetone",    "CC(=O)C",       2.88, 0.15),
    ("Acetonitrile","CC#N",         3.92, 0.15),
    ("Nitromethane","C[N+](=O)[O-]",3.46, 0.20),
]

def get_lang():
    for candidate in ("ru", "RU"):
        try:
            return polarity.Lang(candidate)
        except Exception:
            pass
    try:
        return polarity.Lang.RU
    except Exception:
        return list(polarity.Lang)[0]

def calculate(smiles, lang):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("SMILES parse failed")
    mol = Chem.AddHs(mol)
    return polarity.dipole_debye(mol, lang)

def main():
    lang = get_lang()
    results = []

    print("=" * 100)
    print("DIPOLE FUNCTION TEST")
    print("Function: polarity.dipole_debye")
    print("=" * 100)

    for name, smiles, reference, tolerance in MOLECULES:
        print(f"\n--- {name} ---")
        print(f"SMILES: {smiles}")
        print(f"Reference μ: {reference:.2f} D (approx.)")

        try:
            mu, info = calculate(smiles, lang)
            print(f"Calculated μ: {mu}")
            print(f"Info: {info}")

            if mu is None:
                print("STATUS: UNAVAILABLE")
                results.append((name, None, reference, "UNAVAILABLE"))
                continue

            finite = math.isfinite(mu)
            nonnegative = mu >= 0
            symmetric = name in ("CCl4", "Benzene")

            if symmetric:
                passed = finite and nonnegative and mu <= 0.10
                status = "PASS" if passed else "FAIL: symmetric molecule should have μ≈0"
            else:
                error = abs(mu - reference)
                passed = finite and nonnegative
                status = (
                    f"CALCULATED; error={error:.2f} D; "
                    f"within tolerance={error <= tolerance}"
                )

            print(f"STATUS: {status}")
            results.append((name, mu, reference, status))

        except Exception as exc:
            print(f"EXCEPTION: {type(exc).__name__}: {exc}")
            results.append((name, None, reference, "EXCEPTION"))

    print("\n" + "=" * 100)
    print("SUMMARY")
    print("=" * 100)
    print(f"{'Molecule':<16} {'Calculated':>12} {'Reference':>12} {'Difference':>12}  Status")
    print("-" * 100)

    for name, mu, ref, status in results:
        calculated = f"{mu:.2f} D" if mu is not None else "N/A"
        difference = f"{abs(mu-ref):.2f} D" if mu is not None else "N/A"
        print(f"{name:<16} {calculated:>12} {ref:>10.2f} D {difference:>12}  {status}")

    print("\n" + "=" * 100)
    print("ADDITIONAL STRUCTURAL CHECKS")
    print("=" * 100)

    # Проверка нейтральности, формальных зарядов и радикалов.
    for name, smiles, _, _ in MOLECULES:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        print(
            f"{name:<16} "
            f"formal_charge={Chem.GetFormalCharge(mol):>3} "
            f"radicals={Descriptors.NumRadicalElectrons(mol):>3} "
            f"atoms={mol.GetNumAtoms():>3}"
        )

    print("\nTEST FINISHED")

if __name__ == "__main__":
    main()
