"""Simulate the complete plant: load steps, a solar day and a wind day.

Writes docs/plant_study.svg (charts) and docs/plant_day.svg (animation).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pemwe import simulate

HOURS = np.arange(24) * 3600.0
# Hourly power in kW (thesis, Tables 10 and 11): assumed profiles, not measurements.
SOLAR_KW = np.array([0, 0, 0, 0, 0, 0, 0.57, 13.1, 44.9, 74.5, 96.4, 100,
                     97.5, 89.5, 65.8, 34, 7.61, 0, 0, 0, 0, 0, 0, 0])
WIND_KW = np.array([20, 18, 15, 12, 10, 15, 30, 35, 25, 20, 25, 35,
                    28, 35, 25, 20, 15, 25, 15, 25, 15, 20, 25, 20.0])
DOCS = Path(__file__).parents[1] / "docs"


def run_cases():
    return {
        "Load steps (stack held at 80 °C)": simulate(
            [0, 1200, 2400, 3600], [2000, 1000, 2000, 2000], "current", fixed_temperature=True),
        "Solar day": simulate(HOURS, SOLAR_KW),
        "Wind day": simulate(HOURS, WIND_KW),
    }


def plot(cases):
    rows = [
        ("Power (kW)", [("power_kW", "Electricity"), ("heat_kW", "Waste heat")]),
        ("Mass flow (g/s)", [("h2_g_s", "Hydrogen"), ("o2_g_s", "Oxygen"),
                             ("water_used_g_s", "Water used"),
                             ("water_crossing_g_s", "Water through membrane")]),
        ("Stack voltage (V)", [("stack_voltage_V", None)]),
        ("Temperature (°C)", [("stack_C", "Stack"), ("loop_C", "Water loop")]),
        ("Efficiency", [("efficiency_hhv", "HHV"), ("efficiency_lhv", "LHV")]),
    ]
    fig, axes = plt.subplots(len(rows), 3, figsize=(13, 13), layout="constrained", sharex="col")
    for number, (column, (title, r)) in enumerate(zip(axes.T, cases.items())):
        hours = r["time_s"] / 3600
        column[0].set_title(title)
        column[-1].set_xlabel("Time (h)")
        for ax, (label, lines) in zip(column, rows):
            for name, text in lines:
                y = r[name].copy()
                if label == "Efficiency":
                    y[r["power_kW"] < 1] = np.nan  # no meaning when the plant is almost off
                ax.plot(hours, y, label=text)
            ax.grid(alpha=0.3)
            if number == 0:
                ax.set_ylabel(label)
                if len(lines) > 1:
                    ax.legend(fontsize=8)
    fig.savefig(DOCS / "plant_study.svg", metadata={"Date": None})
    plt.close(fig)


def animate(r, seconds=16):
    """Write an SVG that plays the solar day as an animated plant drawing."""
    at = np.linspace(4, 19, 61) * 3600  # one frame every 15 minutes
    value = {k: np.interp(at, r["time_s"], r[k]) for k in ("power_kW", "stack_C", "h2_g_s")}
    total = np.concatenate([[0], np.cumsum(np.diff(r["time_s"]) * (
        r["h2_g_s"][1:] + r["h2_g_s"][:-1]) / 2)]) / 1000
    kg = np.interp(at, r["time_s"], total)
    noon = len(at) // 2

    def play(attribute, values):
        return (f'<animate attributeName="{attribute}" dur="{seconds}s" repeatCount="indefinite" '
                f'values="{";".join(values)}"/>')

    def number(x, y, texts):
        """Text that changes with time: one element per value, shown in turn."""
        n, out = len(texts), []
        start = 0
        for k in range(1, n + 1):
            if k < n and texts[k] == texts[start]:
                continue
            shown = ["visible" if start <= j < k else "hidden" for j in range(n)]
            first = "visible" if start <= noon < k else "hidden"
            out.append(f'<text x="{x}" y="{y}" class="n" visibility="{first}">{texts[start]}'
                       f'<animate attributeName="visibility" calcMode="discrete" dur="{seconds}s" '
                       f'repeatCount="indefinite" values="{";".join(shown)}"/></text>')
            start = k
        return "".join(out)

    def color(t):
        share = min(max((t - 20) / 60, 0), 1)
        return "#%02x%02x%02x" % tuple(
            round(a + share * (b - a)) for a, b in zip((120, 160, 190), (214, 92, 56)))

    sun_y = 150 - 90 * np.sin(np.pi * np.clip((at / 3600 - 5.5) / 11.5, 0, 1))
    sun_x = 60 + 110 * (at - at[0]) / (at[-1] - at[0])
    fill = 150 * kg / kg[-1]
    heat = [color(t) for t in value["stack_C"]]
    flow = [f"{x:.2f}" for x in value["h2_g_s"] / value["h2_g_s"].max()]
    light = [f"{x:.2f}" for x in value["power_kW"] / value["power_kW"].max()]
    bubbles = "".join(
        f'<circle r="5" fill="#2a9d8f"><animateMotion dur="1.8s" begin="-{k * 0.3:.1f}s" '
        f'repeatCount="indefinite" path="M455 150 H605"/></circle>' for k in range(6))
    current = "".join(
        f'<circle r="4" fill="#e9b44c"><animateMotion dur="1.2s" begin="-{k * 0.3:.1f}s" '
        f'repeatCount="indefinite" path="M200 180 H315"/></circle>' for k in range(4))
    plates = "".join(f'<path d="M{x} 100V240" stroke="#fff" stroke-opacity=".45"/>'
                     for x in range(330, 455, 14))
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 330" role="img"
 aria-label="Animated solar day: solar power, stack temperature and stored hydrogen">
<style>text{{font:14px sans-serif;fill:#33414e;text-anchor:middle}}.n{{font-size:20px;font-weight:bold}}</style>
<rect width="800" height="330" rx="10" fill="#f7f9fa"/>
<circle cx="{sun_x[noon]:.0f}" cy="{sun_y[noon]:.0f}" r="20" fill="#f2b632" opacity="1">
{play("cx", [f"{x:.0f}" for x in sun_x])}{play("cy", [f"{y:.0f}" for y in sun_y])}{play("opacity", light)}</circle>
<path d="M60 215 L90 165 H200 L170 215Z" fill="#30506b" stroke="#fff"/>
<path d="M75 190H185M118 165L95 215M160 165L135 215" stroke="#8fb0c9"/>
<path d="M200 180H315M455 150H605" stroke="#c4ced6" stroke-width="3"/>
<g opacity="1">{play("opacity", light)}{current}</g>
<rect x="315" y="100" width="140" height="140" rx="6" fill="{heat[noon]}">{play("fill", heat)}</rect>{plates}
<g opacity="1">{play("opacity", flow)}{bubbles}</g>
<rect x="605" y="80" width="110" height="160" rx="18" fill="#fff" stroke="#33414e" stroke-width="3"/>
<rect x="611" y="{235 - fill[noon]:.1f}" width="98" height="{fill[noon]:.1f}" rx="12" fill="#2a9d8f" opacity=".75">
{play("y", [f"{235 - f:.1f}" for f in fill])}{play("height", [f"{f:.1f}" for f in fill])}</rect>
<text x="130" y="265">Solar power</text>{number(130, 292, [f"{x:.0f} kW" for x in value["power_kW"]])}
<text x="385" y="265">Stack temperature</text>{number(385, 292, [f"{x:.0f} °C" for x in value["stack_C"]])}
<text x="660" y="265">Hydrogen made</text>{number(660, 292, [f"{x:.1f} kg" for x in kg])}
{number(400, 42, [f"{int(h)}:{round(h % 1 * 60):02d}" for h in at / 3600])}
</svg>
'''
    (DOCS / "plant_day.svg").write_text(svg, encoding="utf-8")


if __name__ == "__main__":
    results = run_cases()
    for name, r in results.items():
        kg = np.trapezoid(r["h2_g_s"], r["time_s"]) / 1000
        kwh = np.trapezoid(r["power_kW"], r["time_s"]) / 3600
        print(f"{name}: {kg:.2f} kg hydrogen from {kwh:.0f} kWh, "
              f"stack voltage up to {r['stack_voltage_V'].max():.1f} V")
    plot(results)
    animate(results["Solar day"])
