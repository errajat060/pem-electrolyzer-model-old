import numpy as np
import pytest

from pemwe import Cell

I = np.linspace(0.01, 3, 100)


def test_standard_nernst_voltage():
    assert Cell(temperature=298.15, p_h2=1, p_o2=1).nernst_voltage == pytest.approx(1.229)


def test_no_losses_at_zero_current():
    cell = Cell()
    assert cell.voltage(0) == pytest.approx(cell.nernst_voltage)


def test_voltage_rises_and_efficiency_falls():
    cell = Cell()
    assert np.all(np.diff(cell.voltage(I)) > 0)
    assert np.all(np.diff(cell.efficiency_hhv(I)) < 0)


def test_faraday_energy_at_thermoneutral_voltage():
    # 1.481 V corresponds to the higher heating value, so efficiency is 1 there.
    cell = Cell()
    v = cell.voltage(1.0)
    assert cell.efficiency_hhv(1.0) == pytest.approx(1.481 / v, rel=2e-3)


def test_hotter_and_thinner_cells_need_less_voltage():
    assert Cell(temperature=353.15).voltage(2) < Cell(temperature=333.15).voltage(2)
    assert Cell(membrane_cm=0.005).voltage(2) < Cell(membrane_cm=0.0178).voltage(2)


@pytest.mark.parametrize("kwargs", [{"temperature": -1}, {"water_content": 0.5}, {"p_h2": 0}])
def test_bad_cell_is_rejected(kwargs):
    with pytest.raises(ValueError):
        Cell(**kwargs)


def test_negative_current_is_rejected():
    with pytest.raises(ValueError):
        Cell().voltage(-1)
