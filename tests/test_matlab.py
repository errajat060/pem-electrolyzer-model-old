"""Python must reproduce the voltages that MATLAB wrote to data/."""

import numpy as np
import pytest
from conftest import ROOT

from pemwe import Cell

CASES = {
    "base": {},
    "T60": {"temperature": 333.15},
    "T90": {"temperature": 363.15},
    "membrane62": {"membrane_cm": 0.00625},
    "membrane162": {"membrane_cm": 0.01625},
    "i0_low": {"i0": 0.7e-4},
    "i0_high": {"i0": 1.3e-4},
}


@pytest.mark.parametrize("name", CASES)
def test_same_voltage_as_matlab(name):
    table = np.genfromtxt(ROOT / "data" / "matlab_results.csv", delimiter=",", names=True)
    voltage = Cell(**CASES[name]).voltage(table["current_density"])
    np.testing.assert_allclose(voltage, table[name], rtol=1e-12)
