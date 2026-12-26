"""Least-cost hourly operation of a PEM electrolyzer as a small MILP."""

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

from .cell import Cell


@dataclass(frozen=True)
class Plant:
    """Electrolyzer plant with rated DC power in MW at `rated_current`."""

    power_mw: float = 10.0
    min_load: float = 0.1
    rated_current: float = 2.0
    segments: int = 8
    cell: Cell = field(default_factory=Cell)

    def __post_init__(self):
        if self.power_mw <= 0 or self.rated_current <= 0:
            raise ValueError("power_mw and rated_current must be positive")
        if not 0 < self.min_load < 1:
            raise ValueError("min_load must be between 0 and 1")
        if self.segments < 1:
            raise ValueError("segments must be at least 1")

    def _curve(self, i):
        """Power (MW) and hydrogen (kg/h) at current density i."""
        i = np.asarray(i, dtype=float)
        rated = self.rated_current * self.cell.voltage(self.rated_current)
        power = self.power_mw * i * self.cell.voltage(i) / rated
        return power, 1000 * power / self.cell.specific_energy(i)

    def hydrogen(self, power_mw):
        """Exact hydrogen output in kg/h at the given power."""
        grid = np.linspace(1e-6, self.rated_current, 20001)
        p, h = self._curve(grid)
        return np.interp(power_mw, p, h)

    def cuts(self):
        """Chords of the concave curve: hydrogen <= slope * power + intercept."""
        grid = np.linspace(1e-6, self.rated_current, 20001)
        p, _ = self._curve(grid)
        points = np.linspace(self.min_load * self.power_mw, self.power_mw, self.segments + 1)
        _, h = self._curve(np.interp(points, p, grid))
        slope = np.diff(h) / np.diff(points)
        return slope, h[:-1] - slope * points[:-1]


@dataclass(frozen=True)
class DispatchResult:
    power: np.ndarray  # MW into the electrolyzer
    grid: np.ndarray  # MW bought
    hydrogen: np.ndarray  # kg/h
    on: np.ndarray  # True when running
    cost: float  # EUR

    @property
    def cost_per_kg(self) -> float:
        total = self.hydrogen.sum()
        return float(self.cost / total) if total > 0 else float("nan")


def solve_dispatch(plant: Plant, price, renewable, demand_kg: float) -> DispatchResult:
    """Meet a total hydrogen demand at the lowest electricity cost.

    `price` is in EUR/MWh and `renewable` in MW, one value per hour. On-site
    renewable power is free and any surplus is curtailed.
    """
    price = np.asarray(price, dtype=float)
    renewable = np.asarray(renewable, dtype=float)
    if price.ndim != 1 or price.shape != renewable.shape or price.size == 0:
        raise ValueError("price and renewable must be 1-D and equally long")
    if not (np.isfinite(price).all() and np.isfinite(renewable).all()):
        raise ValueError("price and renewable must be finite")
    if np.any(renewable < 0) or demand_kg < 0:
        raise ValueError("renewable and demand_kg must not be negative")

    slope, intercept = plant.cuts()
    n, k = price.size, slope.size
    # Variable order: power, grid, hydrogen, on
    a = lil_matrix((n * (k + 3) + 1, 4 * n))
    low = np.full(a.shape[0], -np.inf)
    high = np.zeros(a.shape[0])
    row = 0
    for t in range(n):
        p, g, h, on = t, n + t, 2 * n + t, 3 * n + t
        for m, b in zip(slope, intercept):
            a[row, h], a[row, p], a[row, on] = 1, -m, -b
            row += 1
        a[row, p], a[row, on] = 1, -plant.power_mw
        row += 1
        a[row, p], a[row, on] = -1, plant.min_load * plant.power_mw
        row += 1
        a[row, p], a[row, g] = 1, -1
        high[row] = renewable[t]
        row += 1
    a[row, 2 * n : 3 * n] = 1
    low[row], high[row] = demand_kg, np.inf

    upper = np.concatenate([np.full(2 * n, plant.power_mw), np.full(n, np.inf), np.ones(n)])
    result = milp(
        np.concatenate([np.zeros(n), price, np.zeros(2 * n)]),
        integrality=np.concatenate([np.zeros(3 * n), np.ones(n)]),
        bounds=Bounds(np.zeros(4 * n), upper),
        constraints=LinearConstraint(a.tocsr(), low, high),
        options={"mip_rel_gap": 1e-6},
    )
    if result.status == 2:
        raise ValueError("infeasible: the plant cannot make this much hydrogen")
    if not result.success:
        raise RuntimeError(result.message)
    p, g, h, on = np.split(result.x, 4)
    return DispatchResult(p, g, h, on > 0.5, float(result.fun))
