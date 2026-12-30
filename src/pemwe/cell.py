"""Steady-state polarization model of a PEM water electrolysis cell.

Cell voltage = Nernst voltage + activation loss (Tafel) + membrane loss.
Current densities are in A/cm2, temperatures in K, pressures in bar.
matlab/pem_cell.m holds the same model.
"""

from dataclasses import dataclass

import numpy as np

R = 8.314462618  # J/(mol K)
F = 96485.33212  # C/mol
M_H2 = 2.01588e-3  # kg/mol
HHV_H2 = 39.4  # kWh/kg


@dataclass(frozen=True)
class Cell:
    """One PEM cell. Kinetics and membrane defaults follow the earlier study."""

    temperature: float = 353.15
    p_h2: float = 30.0
    p_o2: float = 1.0
    membrane_cm: float = 0.0125
    water_content: float = 14.0  # membrane in equilibrium with saturated vapour
    i0: float = 1e-4
    alpha: float = 0.5

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} must be positive")
        if self.conductivity <= 0:
            raise ValueError("water_content is too low: membrane does not conduct")

    @property
    def conductivity(self) -> float:
        """Membrane conductivity in S/cm (Springer et al., 1991)."""
        base = 0.005139 * self.water_content - 0.00326
        return base * np.exp(1268.0 * (1 / 303.15 - 1 / self.temperature))

    @property
    def nernst_voltage(self) -> float:
        """Open-circuit voltage with a liquid water activity of 1."""
        t = self.temperature
        e0 = 1.229 - 0.9e-3 * (t - 298.15)
        return e0 + R * t / (2 * F) * np.log(self.p_h2 * np.sqrt(self.p_o2))

    def losses(self, i):
        """Return the activation and ohmic losses in V."""
        i = np.asarray(i, dtype=float)
        if np.any(i < 0):
            raise ValueError("current density must not be negative")
        tafel = R * self.temperature / (2 * self.alpha * F)
        activation = tafel * np.log(np.maximum(i, self.i0) / self.i0)
        return activation, i * self.membrane_cm / self.conductivity

    def voltage(self, i):
        """Cell voltage in V."""
        return self.nernst_voltage + sum(self.losses(i))

    def specific_energy(self, i):
        """Electricity use of the cell in kWh per kg of hydrogen."""
        return self.voltage(i) * 2 * F / M_H2 / 3.6e6

    def efficiency_hhv(self, i):
        """Voltage efficiency based on the higher heating value."""
        return HHV_H2 / self.specific_energy(i)
