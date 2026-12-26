"""Solve the example day, compare it with flat operation and draw the figure."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from case import DEMAND_KG, HOURS, PLANT, PRICE, RENEWABLE

from pemwe import solve_dispatch

best = solve_dispatch(PLANT, PRICE, RENEWABLE, DEMAND_KG)

# Benchmark: the same hydrogen at constant load all day.
levels = np.linspace(0.1, PLANT.power_mw, 100001)
flat = np.interp(DEMAND_KG / 24, PLANT.hydrogen(levels), levels)
flat_cost = float(PRICE @ np.clip(flat - RENEWABLE, 0, None))

print(f"Optimised: {best.cost:8.0f} EUR, {best.cost_per_kg:.2f} EUR/kg, {best.on.sum()} h running")
print(f"Flat load: {flat_cost:8.0f} EUR, {flat_cost / DEMAND_KG:.2f} EUR/kg at {flat:.2f} MW")
print(f"Saving:    {100 * (1 - best.cost / flat_cost):8.1f} %")

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
i = np.linspace(0.01, 2.5, 200)
cell = PLANT.cell
activation, ohmic = cell.losses(i)
base = np.full_like(i, cell.nernst_voltage)
left.stackplot(i, base, activation, ohmic,
               labels=["Nernst", "Activation", "Membrane"],
               colors=["#c9d6df", "#2a6f97", "#e08e45"])
left.set(xlabel="Current density (A/cm²)", ylabel="Cell voltage (V)", ylim=(1, 2.2),
         xlim=(0, 2.5), title="Where the voltage goes")
left.legend(loc="lower right", fontsize=8)
right.bar(HOURS, best.power - best.grid, color="#5b9f6b", label="On-site renewable (MW)")
right.bar(HOURS, best.grid, bottom=best.power - best.grid, color="#2a6f97", label="Grid (MW)")
right.set(xlabel="Hour", ylabel="Electrolyzer power (MW)", ylim=(0, 14), title="Least-cost operation")
price_axis = right.twinx()
price_axis.step(HOURS, PRICE, where="mid", color="#e08e45", label="Price (EUR/MWh)")
price_axis.set(ylabel="Price (EUR/MWh)", ylim=(0, 180))
handles = [*right.get_legend_handles_labels()[0], *price_axis.get_legend_handles_labels()[0]]
right.legend(handles=handles, loc="upper left", fontsize=8)
fig.savefig(Path(__file__).parents[1] / "docs" / "example.svg", metadata={"Date": None})
