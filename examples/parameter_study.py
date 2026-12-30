"""Parameter study and 24-hour wind day with the settings of the earlier study."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pemwe import Cell, Stack

# Hourly wind power in kW (from the earlier study): an assumed profile, not a measurement.
WIND_KW = np.array([20, 18, 15, 12, 10, 15, 30, 35, 25, 20, 25, 35,
                    28, 35, 25, 20, 15, 25, 15, 25, 15, 20, 25, 20.0])

if __name__ == "__main__":
    i = np.linspace(0, 2, 201)
    studies = {
        "Temperature": [(f"{t} °C", {"temperature": t + 273.15}) for t in (60, 70, 80, 90)],
        "Membrane thickness": [(f"{d} µm", {"membrane_cm": d * 1e-4}) for d in (62.5, 125, 162.5)],
        "Exchange current density": [(f"{x:.1e} A/cm²", {"i0": x}) for x in (0.7e-4, 1e-4, 1.3e-4)],
    }
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    for ax, (title, cases) in zip(axes.flat, studies.items()):
        print(title)
        for color, (label, change) in zip(plt.cm.viridis(np.linspace(0, 0.85, len(cases))), cases):
            voltage = Cell(**change).voltage(i)
            ax.plot(i, voltage, color=color, label=label)
            print(f"  {label:>14}: {voltage[100]:.3f} V at 1 A/cm², {voltage[-1]:.3f} V at 2 A/cm²")
        ax.set(title=title, xlabel="Current density (A/cm²)", ylabel="Cell voltage (V)",
               xlim=(0, 2), ylim=(1.2, 1.85))
        ax.legend(loc="lower right")
        ax.grid(alpha=0.3)

    stack = Stack()
    density = stack.current_density(WIND_KW)
    hydrogen = stack.hydrogen_g_s(density)
    efficiency = stack.cell.efficiency_hhv(density)
    print(f"Wind day: {hydrogen.sum() * 3.6:.2f} kg hydrogen from {WIND_KW.sum():.0f} kWh, "
          f"HHV efficiency {efficiency.min():.1%} to {efficiency.max():.1%}")
    ax = axes.flat[3]
    ax.bar(range(24), WIND_KW, color="#c9d6df", label="Wind power (kW)")
    ax.set(title="24-hour wind day, 50-cell stack", xlabel="Hour", ylabel="Power (kW)", ylim=(0, 48))
    right = ax.twinx()
    right.plot(range(24), hydrogen, "o-", color="#2a6f97", label="Hydrogen (g/s)")
    right.set(ylabel="Hydrogen (g/s)", ylim=(0, 0.32))
    handles = [*ax.get_legend_handles_labels()[0], *right.get_legend_handles_labels()[0]]
    ax.legend(handles=handles, loc="upper right")
    fig.savefig(Path(__file__).parents[1] / "docs" / "parameter_study.svg", metadata={"Date": None})
