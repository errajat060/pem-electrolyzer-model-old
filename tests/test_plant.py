"""The plant model must match MATLAB and conserve mass, charge and energy."""

import sys

import numpy as np
import pytest
from conftest import ROOT

from pemwe.plant import F, HHV, M_H2, PlantParameters, cell_state, simulate

sys.path.insert(0, str(ROOT / "examples"))
from plant_study import run_cases  # noqa: E402

Q = PlantParameters()


@pytest.fixture(scope="module")
def cases():
    return dict(zip(("steps", "solar", "wind"), run_cases().values()))


@pytest.mark.parametrize("name", ["steps", "solar", "wind"])
def test_same_as_matlab(cases, name):
    table = np.genfromtxt(ROOT / "data" / "plant_matlab.csv", delimiter=",", names=True,
                          dtype=None, encoding="utf-8")
    table = table[table["case"] == name]
    for column in table.dtype.names[1:]:
        ours = cases[name][column][::10]
        scale = np.nanmax(np.abs(ours))
        np.testing.assert_allclose(ours, table[column], rtol=0, atol=1e-4 * scale, err_msg=column)


def test_stack_uses_the_given_power(cases):
    from plant_study import HOURS, SOLAR_KW

    r = cases["solar"]
    np.testing.assert_allclose(r["power_kW"], np.interp(r["time_s"], HOURS, SOLAR_KW), atol=1e-6)


def test_faraday_and_energy_balance(cases):
    for r in cases.values():
        h2 = r["current_A"] * Q.cells / (2 * F)
        np.testing.assert_allclose(r["h2_g_s"], 1000 * h2 * M_H2)
        water_in = r["water_used_g_s"]
        np.testing.assert_allclose(water_in, r["h2_g_s"] + r["o2_g_s"], rtol=1e-4)
        exothermic = r["heat_kW"] > 0
        np.testing.assert_allclose((r["heat_kW"] + h2 * HHV / 1000)[exothermic],
                                   r["power_kW"][exothermic])


def test_controllers_hold_their_setpoints(cases):
    solar = cases["solar"]
    noon = np.abs(solar["time_s"] - 12 * 3600) < 3600
    np.testing.assert_allclose(solar["stack_C"][noon], 80, atol=0.1)
    np.testing.assert_allclose(solar["h2_bar"][noon], 30, atol=0.1)
    assert np.all((solar["level_m"] > 0.2) & (solar["level_m"] < 0.3))


def test_no_water_comes_from_the_dry_cathode():
    assert cell_state(0.0, 353.15, 3e6, Q)["water_flux"] == 0
    assert cell_state(1e4, 353.15, 3e6, Q)["water_flux"] > 0


def test_invalid_input():
    with pytest.raises(ValueError):
        simulate([0, 0], [1, 1])
    with pytest.raises(ValueError):
        simulate([0, 60], [1, -1])
    with pytest.raises(ValueError):
        simulate([0, 60], [1, 1], mode="voltage")
