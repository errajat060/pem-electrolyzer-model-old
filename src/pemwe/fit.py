"""Fit the electrode kinetics to a measured polarization curve."""

from dataclasses import replace

import numpy as np
from scipy.optimize import least_squares

from .cell import Cell


def fit_kinetics(current_density, voltage, cell: Cell | None = None) -> Cell:
    """Return `cell` with i0 and alpha fitted by least squares.

    Temperature, pressures and membrane data must be set in `cell` first.
    """
    cell = cell or Cell()
    i, v = np.asarray(current_density, float), np.asarray(voltage, float)
    if i.shape != v.shape or i.size < 3:
        raise ValueError("need at least three pairs of current density and voltage")

    def model(x):
        return replace(cell, i0=10 ** x[0], alpha=x[1])

    result = least_squares(
        lambda x: model(x).voltage(i) - v,
        x0=[np.log10(cell.i0), cell.alpha],
        bounds=([-12, 0.05], [0, 2]),
        x_scale=[1, 0.1],
        xtol=1e-14, ftol=1e-14, gtol=1e-14,
    )
    return model(result.x)
