import itertools
import shutil
import subprocess

import numpy as np
import pytest
from case import DEMAND_KG, PLANT, PRICE, RENEWABLE
from conftest import ROOT
from export_gams import gams_data
from scipy.optimize import linprog

from pemwe import Plant, solve_dispatch


def test_result_respects_all_limits():
    r = solve_dispatch(PLANT, PRICE, RENEWABLE, DEMAND_KG)
    tol = 1e-6
    assert r.hydrogen.sum() >= DEMAND_KG - tol
    assert np.all(r.power <= RENEWABLE + r.grid + tol)
    assert np.all(r.power[r.on] >= PLANT.min_load * PLANT.power_mw - tol)
    assert np.all(np.abs(r.power[~r.on]) < tol)
    assert np.all(r.hydrogen <= PLANT.hydrogen(r.power) + 1e-3)
    assert r.cost == pytest.approx(PRICE @ r.grid)


def test_piecewise_curve_is_close_and_never_optimistic():
    slope, intercept = PLANT.cuts()
    p = np.linspace(1, 10, 500)
    approx = np.min(slope[:, None] * p + intercept[:, None], axis=0)
    exact = PLANT.hydrogen(p)
    assert np.all(np.diff(slope) < 0)
    assert np.all(approx <= exact + 1e-3)
    assert np.max(1 - approx / exact) < 0.005


def test_matches_brute_force_over_all_on_off_patterns():
    plant = Plant(power_mw=5, min_load=0.4, segments=3)
    price, wind = np.array([50.0, -5, 80, 20]), np.array([1.0, 0, 3, 0])
    slope, intercept = plant.cuts()
    demand = 1.6 * plant.hydrogen(5)
    best = np.inf
    for on in itertools.product([0, 1], repeat=4):
        a, b = [], []
        for t, k in itertools.product(range(4), range(3)):
            row = np.zeros(12)
            row[8 + t], row[t] = 1, -slope[k]
            a.append(row)
            b.append(intercept[k] * on[t])
        for t in range(4):
            row = np.zeros(12)
            row[t], row[4 + t] = 1, -1
            a.append(row)
            b.append(wind[t])
        a.append(np.r_[np.zeros(8), -np.ones(4)])
        b.append(-demand)
        bounds = [(2 * o, 5 * o) for o in on] + [(0, 5)] * 4 + [(0, None)] * 4
        r = linprog(np.r_[np.zeros(4), price, np.zeros(4)], a, b, bounds=bounds)
        best = min(best, r.fun if r.success else np.inf)
    assert solve_dispatch(plant, price, wind, demand).cost == pytest.approx(best, abs=1e-3)


def test_free_renewables_cost_nothing():
    r = solve_dispatch(PLANT, np.full(5, 50.0), np.full(5, 10.0), 500)
    assert r.cost == pytest.approx(0, abs=1e-6)


def test_impossible_demand_and_bad_input_are_rejected():
    with pytest.raises(ValueError, match="infeasible"):
        solve_dispatch(PLANT, PRICE, RENEWABLE, 1e6)
    with pytest.raises(ValueError):
        solve_dispatch(PLANT, PRICE, RENEWABLE[:5], 10)
    with pytest.raises(ValueError):
        solve_dispatch(PLANT, [np.nan], [0], 0)


@pytest.mark.skipif(shutil.which("gams") is None, reason="GAMS is not installed")
def test_gams_gives_the_same_cost(tmp_path):
    (tmp_path / "data.inc").write_text(gams_data(PLANT, PRICE, RENEWABLE, DEMAND_KG))
    shutil.copy(ROOT / "gams" / "dispatch.gms", tmp_path)
    run = subprocess.run(["gams", "dispatch.gms", "lo=2"], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    cost = float((tmp_path / "result.txt").read_text())
    assert cost == pytest.approx(solve_dispatch(PLANT, PRICE, RENEWABLE, DEMAND_KG).cost, rel=1e-5)
