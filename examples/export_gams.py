"""Write the example case as gams/data.inc."""

from pathlib import Path

from case import DEMAND_KG, PLANT, PRICE, RENEWABLE


def gams_data(plant, price, renewable, demand):
    slope, intercept = plant.cuts()

    def table(name, key, values):
        rows = "\n".join(f"  {key}{n} {v:.12g}" for n, v in enumerate(values, 1))
        return f"PARAMETER {name}({key}) /\n{rows}\n/;\n"

    return (
        f"SET t / t1*t{len(price)} /;\nSET k / k1*k{len(slope)} /;\n"
        f"SCALAR pmax / {plant.power_mw:.12g} /;\n"
        f"SCALAR pmin / {plant.min_load * plant.power_mw:.12g} /;\n"
        f"SCALAR demand / {demand:.12g} /;\n"
        + table("price", "t", price)
        + table("renewable", "t", renewable)
        + table("slope", "k", slope)
        + table("intercept", "k", intercept)
    )


if __name__ == "__main__":
    path = Path(__file__).parents[1] / "gams" / "data.inc"
    path.write_text(gams_data(PLANT, PRICE, RENEWABLE, DEMAND_KG))
    print(f"wrote {path}")
