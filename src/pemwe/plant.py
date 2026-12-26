"""Dynamic model of a complete PEM electrolyzer plant.

Stack, water loop with cooler and separator tank, and hydrogen line with dryer
and pressure valve. Three PI controllers hold the stack temperature, the tank
level and the hydrogen pressure. matlab/pem_plant.m holds the same model.

SI units throughout: A/m2, K, Pa, kg, mol. Results use the units in their names.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .cell import F, R

M_H2, M_O2, M_H2O = 2.01588e-3, 31.9988e-3, 18.01528e-3  # kg/mol
HHV, LHV = 285.8e3, 241.8e3  # J/mol of hydrogen
CP_WATER, RHO_WATER = 4186.0, 1000.0  # J/(kg K), kg/m3
P_ATM = 101325.0


@dataclass(frozen=True)
class PlantParameters:
    # Stack
    cells: int = 50
    area: float = 0.028  # m2 per cell
    membrane: float = 125e-6  # m
    gdl_anode: float = 25e-6  # m, gas diffusion layer
    gdl_cathode: float = 250e-6  # m
    i0: float = 1.0  # A/m2
    alpha: float = 0.5
    gdl_diffusivity: float = 7e-6  # m2/s, water vapour
    membrane_density: float = 2000.0  # kg/m3, dry
    membrane_weight: float = 1.1  # kg/mol
    permeability: float = 1.58e-18  # m2
    mea_density: float = 1800.0  # kg/m3
    mea_cp: float = 870.0  # J/(kg K)
    channel_width: float = 0.01  # m, square channels
    channels: int = 8  # per cell and side
    # Water loop
    cooler_ua: float = 300.0 * 15.0  # W/K
    loop_volume: float = 5e-3  # m3 of water in cooler and pipes
    tank_area: float = 0.05  # m2
    circulation_max: float = 0.2  # kg/s
    supply_max: float = 0.02  # kg/s
    # Hydrogen line
    dryer_volume: float = 1e-4  # m3
    dryer_efficiency: float = 0.999
    valve_area: float = math.pi * 0.009**2 / 4  # m2, fully open
    discharge: float = 0.64
    # Setpoints and surroundings
    temperature_set: float = 353.15
    level_set: float = 0.25  # m
    pressure_set: float = 3e6
    ambient: float = 293.15

    @property
    def channel_volume(self):
        """Volume of the flow channels of one side of the stack in m3."""
        section = self.channel_width**2 * self.channels * self.cells
        return section * math.sqrt(self.area)

    @property
    def stack_heat_capacity(self):
        """MEA plus water in the anode channels, J/K."""
        thickness = self.membrane + self.gdl_anode + self.gdl_cathode
        mea = self.mea_density * self.area * thickness * self.cells
        return mea * self.mea_cp + RHO_WATER * self.channel_volume * CP_WATER


def saturation_pressure(t):
    """Vapour pressure of water in Pa (Antoine equation)."""
    return math.exp(23.1964 - 3816.44 / (t - 46.13))


def membrane_water(a):
    """Water molecules per acid group at water activity a (Springer et al.)."""
    if a <= 1:
        return 0.043 + 17.81 * a - 39.85 * a**2 + 36.0 * a**3
    return 14.003 + 1.4 * (a - 1)


def cell_state(i, t, p_c, q):
    """Voltage and water transport of one cell.

    i in A/m2, t in K, cathode pressure p_c in Pa. Returns a dict with the
    voltage and its parts in V and the water crossing the membrane in mol/(m2 s).
    """
    p_a = P_ATM
    p_sat = saturation_pressure(t)
    y_a = min(p_sat / p_a, 1.0)
    used = i / (2 * F)
    k_a = p_a * q.gdl_diffusivity / (R * t) / q.gdl_anode
    k_c = p_c * q.gdl_diffusivity / (R * t) / q.gdl_cathode
    # The cathode gas is saturated: far more water crosses than it can hold.
    y_c = min(p_sat / p_c, 1.0)
    diffusivity = 1.25e-10 * math.exp(2416 * (1 / 303.15 - 1 / t))
    acid = q.membrane_density / q.membrane_weight
    viscosity = 8.02e-6 + 4.0e-8 * (t - 273.15)  # water vapour, Pa s

    def water(flux):
        y_acl = y_a - (flux + used) / k_a
        y_ccl = y_c + flux / k_c
        wet_a = membrane_water(max(y_acl * p_a / p_sat, 0.0))
        wet_c = membrane_water(max(y_ccl * p_c / p_sat, 0.0))
        return y_acl, y_ccl, wet_a, wet_c

    def surplus(flux):
        y_acl, y_ccl, wet_a, wet_c = water(flux)
        diffusion = diffusivity * acid * (wet_a - wet_c) / q.membrane
        drag = (0.0029 * wet_a**2 + 0.05 * wet_a) * i / F
        upstream = p_a * y_acl if p_a > p_c else p_c * y_ccl
        pressure = (p_a - p_c) * q.permeability * upstream / (R * t * viscosity * q.membrane)
        return diffusion + drag + pressure - flux

    # No water is fed to the cathode, so none can flow back to the anode.
    flux = 0.0
    if surplus(0.0) > 0:
        flux = brentq(surplus, 0.0, y_a * k_a - used, xtol=1e-14, rtol=1e-13)
    _, _, wet_a, wet_c = water(flux)
    conductivity = 100 * (0.005139 * max((wet_a + wet_c) / 2, 1.0) - 0.00326)
    conductivity *= math.exp(1268 * (1 / 303.15 - 1 / t))

    oxygen = max((1 - y_a) * p_a, 1.0) / P_ATM
    hydrogen = max((1 - y_c) * p_c, 1.0) / P_ATM
    nernst = 1.229 - 0.9e-3 * (t - 298.15)
    nernst += R * t / (2 * F) * math.log(hydrogen * math.sqrt(oxygen))
    activation = R * t / (2 * q.alpha * F) * math.log(max(i, q.i0) / q.i0)
    ohmic = i * q.membrane / conductivity
    return {
        "voltage": nernst + activation + ohmic,
        "nernst": nernst,
        "activation": activation,
        "ohmic": ohmic,
        "water_flux": flux,
        "water_content": (wet_a + wet_c) / 2,
    }


def operating_point(demand, mode, t, p_c, q):
    """Current density in A/m2 and cell state for a current (A) or power (W)."""
    if mode == "current":
        i = max(demand, 0.0) / q.area
        return i, cell_state(i, t, p_c, q)
    if demand <= 0:
        return 0.0, cell_state(0.0, t, p_c, q)
    i = demand / (q.cells * q.area * 1.8)
    for _ in range(100):
        state = cell_state(i, t, p_c, q)
        new = demand / (q.cells * q.area * state["voltage"])
        if abs(new - i) <= 1e-11 * i:
            return new, cell_state(new, t, p_c, q)
        i = new
    raise RuntimeError("no operating point found")


def _pi(error, integral, kp, ki, low, high):
    """PI controller with limits. The integral stops while the output is limited."""
    raw = kp * error + integral
    output = min(max(raw, low), high)
    stuck = (raw > high and error > 0) or (raw < low and error < 0)
    return output, 0.0 if stuck else ki * error


def _derivatives(time, x, demand, mode, fixed, q):
    t_stack, t_loop, level, p_c, int_t, int_l, int_p, pump, supply, valve = x
    i, cell = operating_point(demand(time), mode, t_stack, p_c, q)
    total = q.cells * q.area
    h2 = i / (2 * F) * total  # mol/s
    crossing = cell["water_flux"] * total * M_H2O
    p_sat = saturation_pressure(t_stack)
    latent = 2.501e6 - 2361.0 * (t_stack - 273.15)
    vapour_o2 = h2 / 2 * p_sat / max(P_ATM - p_sat, 1e3) * M_H2O
    vapour_h2 = h2 * p_sat / max(p_c - p_sat, 1e3) * M_H2O

    cmd_t, d_int_t = _pi(t_stack - q.temperature_set, int_t, 1.0, 0.1, 0.05, 1.0)
    cmd_l, d_int_l = _pi(q.level_set - level, int_l, 100.0, 1e-3, 0.0, 1.0)
    cmd_p, d_int_p = _pi((p_c - q.pressure_set) / 1e6, int_p, 0.1, 0.1, 0.0, 1.0)

    # Heat: everything above the reaction enthalpy, minus evaporation and cooling
    heat = i * total * cell["voltage"] - h2 * HHV - (vapour_o2 + vapour_h2) * latent
    flow = pump * q.circulation_max
    d_stack = (heat - flow * CP_WATER * (t_stack - t_loop)) / q.stack_heat_capacity
    make_up = supply * q.supply_max
    loop_mass = RHO_WATER * (q.loop_volume + q.tank_area * max(level, 0.0))
    capacity = flow * CP_WATER  # W/K
    cooling = capacity * -math.expm1(-q.cooler_ua / capacity) * (t_loop - q.ambient)
    d_loop = capacity * (t_stack - t_loop) - cooling
    d_loop -= make_up * CP_WATER * (t_loop - q.ambient)
    d_loop /= loop_mass * CP_WATER

    d_level = (make_up - h2 * M_H2O - vapour_o2 - crossing) / (RHO_WATER * q.tank_area)

    # Choked flow of hydrogen through the pressure valve
    choked = 0.6847 * q.discharge * q.valve_area * p_c * math.sqrt(1 / (R * t_stack * M_H2))
    outflow = valve * choked if p_c > 1.9 * P_ATM else 0.0
    d_pressure = (h2 - outflow) * R * t_stack / (q.channel_volume + q.dryer_volume)

    return [
        0.0 if fixed else d_stack, d_loop, d_level, d_pressure,
        d_int_t, d_int_l, d_int_p,
        cmd_t - pump, cmd_l - supply, (cmd_p - valve) / 0.1,
    ]


def simulate(times, demand, mode="power", fixed_temperature=False, start=None, step=60.0,
             parameters=None):
    """Simulate the plant and return a dict of time series.

    `demand` holds power in kW (mode "power", linear between points) or current
    in A (mode "current", constant until the next point). `fixed_temperature`
    holds the stack at its setpoint. `start` is the initial temperature in K.
    """
    q = parameters or PlantParameters()
    if mode not in ("power", "current"):
        raise ValueError("mode must be 'power' or 'current'")
    times, demand = np.asarray(times, float), np.asarray(demand, float)
    if times.ndim != 1 or times.shape != demand.shape or times.size < 2:
        raise ValueError("times and demand must be 1-D, equally long, two or more points")
    if np.any(np.diff(times) <= 0) or np.any(demand < 0):
        raise ValueError("times must increase and demand must not be negative")

    t0 = q.temperature_set if fixed_temperature else (start or q.ambient)
    x = np.array([t0, q.ambient, q.level_set, P_ATM * 1.5, 0.05, 0, 0, 0.05, 0, 0])
    grid, states, inputs = [], [], []
    # One solver run per input interval, so that no step is skipped
    for k in range(times.size - 1):
        a, b = times[k], times[k + 1]
        if mode == "power":
            slope = (demand[k + 1] - demand[k]) / (b - a)
            signal = lambda s, a=a, k=k, m=slope: 1000 * (demand[k] + m * (s - a))  # noqa: E731
        else:
            signal = lambda s, k=k: demand[k]  # noqa: E731
        points = np.linspace(a, b, max(int(round((b - a) / step)), 1) + 1)
        run = solve_ivp(_derivatives, (a, b), x, "BDF", points, rtol=1e-7, atol=1e-8,
                        args=(signal, mode, fixed_temperature, q))
        if not run.success:
            raise RuntimeError(run.message)
        x = run.y[:, -1]
        grid.extend(points)
        states.extend(run.y.T)
        inputs.extend(signal(s) for s in points)
    return _results(np.array(grid), np.array(states), inputs, mode, q)


def _results(grid, states, inputs, mode, q):
    rows = []
    for x, value in zip(states, inputs):
        i, cell = operating_point(value, mode, x[0], x[3], q)
        total = q.cells * q.area
        h2 = i / (2 * F) * total
        rows.append({
            "current_A": i * q.area,
            "stack_voltage_V": q.cells * cell["voltage"],
            "power_kW": i * total * cell["voltage"] / 1000,
            "heat_kW": max(i * total * cell["voltage"] - h2 * HHV, 0) / 1000,
            "h2_g_s": 1000 * h2 * M_H2,
            "o2_g_s": 1000 * h2 / 2 * M_O2,
            "water_used_g_s": 1000 * h2 * M_H2O,
            "water_crossing_g_s": 1000 * cell["water_flux"] * total * M_H2O,
            "efficiency_hhv": HHV / (2 * F) / cell["voltage"] if i > 0 else np.nan,
            "efficiency_lhv": LHV / (2 * F) / cell["voltage"] if i > 0 else np.nan,
            "nernst_V": cell["nernst"],
            "activation_V": cell["activation"],
            "ohmic_V": cell["ohmic"],
            "water_content": cell["water_content"],
        })
    out = {name: np.array([r[name] for r in rows]) for name in rows[0]}
    out.update(
        time_s=grid, stack_C=states[:, 0] - 273.15, loop_C=states[:, 1] - 273.15,
        level_m=states[:, 2], h2_bar=states[:, 3] / 1e5,
        circulation_kg_s=states[:, 7] * q.circulation_max,
        supply_kg_s=states[:, 8] * q.supply_max, valve=states[:, 9],
    )
    return out
