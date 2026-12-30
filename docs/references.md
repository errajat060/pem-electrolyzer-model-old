# References

Where each equation and number comes from. Where the original source could not be confirmed, this page says so.

## Equations

| Used in | What | Source |
|---|---|---|
| `cell.py`, `plant.py` | Temperature term of the reversible voltage, 1.229 − 0.0009 (T − 298) | Commonly credited to Harrison et al. [1]; not checked in the original paper |
| `cell.py`, `plant.py` | Tafel and Nernst equations, Faraday's law | Textbook electrochemistry |
| `cell.py`, `plant.py` | Membrane conductivity and water content λ | Springer et al. [2] |
| `plant.py` | Drag coefficient 0.0029 λ² + 0.05 λ | Dutta et al. [3], as listed in a [review table](https://arxiv.org/abs/1811.10091) |
| `plant.py` | Vapour pressure of water | Antoine equation; origin of the constants not confirmed. Within 1.2 % of steam-table values from 20 to 90 °C |
| `plant.py` | Water diffusivity 1.25·10⁻¹⁰ m²/s with exp(2416 (1/303.15 − 1/T)), permeability 1.58·10⁻¹⁸ m² | Values used in the MathWorks example [4]; original source not found |
| `plant.py` | Vapour viscosity, heat of evaporation | Linear approximations, written for this repository |

## Parameters

| What | Source |
|---|---|
| Stack size, layer thickness, i0, controller gains, cooler and pump sizes | MathWorks example [4], as used in the earlier study |
| α = 0.5 | Earlier study |
| Solar and wind profile | Earlier study: assumed profiles, not measurements |
| Prices, solar power and demand in the dispatch example | Made up |
| Loop water volume, valve discharge coefficient | Assumptions for this repository |

## What is whose work

- The **structure of the plant** (parts, control loops, most parameters) follows the MathWorks example "PEM Electrolysis
  System" [4]. The earlier study extended that example.
- The **code** in this repository is new, written in plain MATLAB and Python.
  It contains no MathWorks code.
- The reference polarization curve used in the earlier study is from Espinosa-López et al. [5]. Its data are not included here.

## Literature

1. K. W. Harrison, E. Hernández-Pacheco, M. Mann, H. Salehfar, "Semiempirical model for determining PEM electrolyzer
   stack characteristics", *Journal of Fuel Cell Science and Technology* 3 (2005) 220–223, [doi:10.1115/1.2174072](https://doi.org/10.1115/1.2174072)
2. T. E. Springer, T. A. Zawodzinski, S. Gottesfeld, "Polymer electrolyte fuel cell model", *Journal of the
   Electrochemical Society* 138 (1991) 2334–2342, [doi:10.1149/1.2085971](https://doi.org/10.1149/1.2085971)
3. S. Dutta, S. Shimpalee, J. W. Van Zee, "Numerical prediction of mass-exchange between cathode and anode channels in a
   PEM fuel cell", *International Journal of Heat and Mass Transfer* 44 (2001) 2029–2042,
   [doi:10.1016/S0017-9310(00)00257-X](https://doi.org/10.1016/S0017-9310(00)00257-X)
4. The MathWorks, Inc., "PEM Electrolysis System", Simscape example. It names two sources: V. Liso et al., *Energies* 11
   (2018) 3273, [doi:10.3390/en11123273](https://doi.org/10.3390/en11123273), and J. Mo et al., *Applied Energy* 177
   (2016) 817–822, [doi:10.1016/j.apenergy.2016.05.154](https://doi.org/10.1016/j.apenergy.2016.05.154)
5. M. Espinosa-López, C. Darras, P. Poggi, R. Glises et al., "Modelling and experimental validation of a 46 kW PEM high
   pressure water electrolyzer", *Renewable Energy* 119 (2018) 160–173,
   [doi:10.1016/j.renene.2017.11.081](https://doi.org/10.1016/j.renene.2017.11.081)
6. P. Virtanen et al., "SciPy 1.0", *Nature Methods* 17 (2020) 261–272, [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2)
7. Q. Huangfu, J. A. J. Hall, "Parallelizing the dual revised simplex method", *Mathematical Programming Computation* 10
   (2018) 119–142, [doi:10.1007/s12532-017-0130-5](https://doi.org/10.1007/s12532-017-0130-5) (HiGHS solver)
