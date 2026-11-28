"""Reporting-only benchmark for approximate gas-phase dipoles.

The reference numbers below are the approximate orientation values supplied
with the audit request.  They are deliberately NOT used as pass/fail unit tests:
they are not a validated literature table, and phase/conformer conditions must
be checked before treating any difference as a model error.  Enable with

    RUN_POLARITY_BENCHMARK=1 pytest tests/test_polarity_benchmark.py -q -s
"""

import math
import os

import pytest
from fastapi.testclient import TestClient

from app import app

pytestmark = pytest.mark.skipif(
    os.environ.get("RUN_POLARITY_BENCHMARK") != "1",
    reason="experimental benchmark is opt-in; set RUN_POLARITY_BENCHMARK=1",
)

# Unverified approximate gas-phase orientations, Debye.  Reporting only.
REFERENCES = [
    ("CCl4", "ClC(Cl)(Cl)Cl", 0.00),
    ("CHCl3", "ClC(Cl)Cl", 1.04),
    ("CH2Cl2", "ClCCl", 1.60),
    ("Benzene", "c1ccccc1", 0.00),
    ("Water", "O", 1.85),
    ("Methanol", "CO", 1.70),
    ("Ethanol", "CCO", 1.69),
    ("Acetone", "CC(=O)C", 2.88),
    ("Acetonitrile", "CC#N", 3.92),
    ("Nitromethane", "C[N+](=O)[O-]", 3.46),
]

client = TestClient(app)


@pytest.mark.parametrize("name,smiles,reference", REFERENCES)
def test_report_approximate_reference_without_hard_tolerance(name, smiles, reference, capsys):
    body = client.get(
        "/polarity/api/analyze",
        params={"smiles": smiles, "system": "dipole", "lang": "en"},
    ).json()
    value = body["dipole"]["value"]

    # The only assertions are about computational validity, not closeness.
    assert value is not None
    assert math.isfinite(value)
    assert body["dipole"]["info"]["applicable"] is True
    assert body["dipole"]["info"]["converged"] is True

    with capsys.disabled():
        delta = value - reference
        print(
            f"{name:13s} smiles={smiles:16s} "
            f"model={value:5.2f} D  approximate_ref={reference:5.2f} D  "
            f"delta={delta:+.2f} D"
        )
