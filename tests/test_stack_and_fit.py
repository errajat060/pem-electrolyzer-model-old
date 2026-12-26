import numpy as np
import pytest

from pemwe import Cell, Stack, fit_kinetics

I = np.linspace(0.05, 2, 30)


def test_power_and_current_are_inverse():
    stack = Stack()
    np.testing.assert_allclose(stack.current_density(stack.power_kw(I)), I, rtol=1e-9)
    assert stack.current_density(0) == pytest.approx(0, abs=1e-12)


def test_energy_balance_of_stack_and_cell():
    stack = Stack()
    kwh_per_kg = stack.power_kw(I) / (stack.hydrogen_g_s(I) * 3.6)
    np.testing.assert_allclose(kwh_per_kg, stack.cell.specific_energy(I))


def test_fit_recovers_known_kinetics():
    truth = Cell(i0=3e-6, alpha=0.7)
    fitted = fit_kinetics(I, truth.voltage(I))
    assert fitted.i0 == pytest.approx(3e-6, rel=1e-3)
    assert fitted.alpha == pytest.approx(0.7, rel=1e-3)


def test_fit_with_noise_predicts_unseen_points():
    truth = Cell(i0=3e-6, alpha=0.7)
    noise = np.random.default_rng(1).normal(0, 0.003, I.size)
    fitted = fit_kinetics(I[::2], (truth.voltage(I) + noise)[::2])
    assert np.max(np.abs(fitted.voltage(I[1::2]) - truth.voltage(I[1::2]))) < 0.006
