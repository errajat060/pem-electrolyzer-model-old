"""A stack of identical cells that follows a given electric power."""

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq

from .cell import F, M_H2, Cell


@dataclass(frozen=True)
class Stack:
    """Cells in series. The default size follows the earlier study."""

    cells: int = 50
    area_cm2: float = 280.0
    cell: Cell = field(default_factory=Cell)

    def power_kw(self, i):
        """DC power at current density i (A/cm2)."""
        return self.cells * self.area_cm2 * np.asarray(i) * self.cell.voltage(i) / 1000

    def current_density(self, power_kw):
        """Current density (A/cm2) at which the stack takes the given power."""

        def solve(power):
            if power < 0:
                raise ValueError("power must not be negative")
            # The voltage never falls below the Nernst voltage, which bounds i.
            top = 1000 * power / (self.cells * self.area_cm2 * self.cell.nernst_voltage)
            return brentq(lambda i: self.power_kw(i) - power, 0, top + 1e-9, xtol=1e-13)

        return np.vectorize(solve, otypes=[float])(power_kw)

    def hydrogen_g_s(self, i):
        """Hydrogen production from Faraday's law, without crossover losses."""
        return 1000 * M_H2 * self.cells * self.area_cm2 * np.asarray(i) / (2 * F)
