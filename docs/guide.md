# Guide for new readers

You need no background in electrolysis or optimization. Read this next to the code.

## The idea in one minute

An electrolyzer uses electricity to split water into hydrogen and oxygen. The current sets **how much hydrogen**
you get. The voltage sets **how much electricity** that hydrogen costs. A higher current makes more hydrogen but
also raises the voltage, so each kilogram becomes more expensive. This model calculates that trade-off and then
picks the best hours to run.

## Words and units

| Symbol | Meaning | Unit |
|---|---|---|
| `i` | Current density: current per area of the cell | A/cm² |
| `temperature` | Cell temperature, 353.15 K = 80 °C | K |
| `p_h2`, `p_o2` | Pressure of hydrogen and oxygen | bar |
| `membrane_cm` | Membrane thickness, 0.0125 cm = 125 µm | cm |
| `water_content` | Water molecules per acid group in the membrane (λ) | none |
| `i0` | Exchange current density: how active the catalyst is, higher is better | A/cm² |
| `alpha` | Charge transfer coefficient: how strongly voltage speeds up the reaction | none |
| `R`, `F` | Gas constant and Faraday constant | J/(mol K), C/mol |

## Step 1: voltage of one cell (`src/pemwe/cell.py`, `matlab/pem_cell.m`)

The voltage is a sum of three parts. The numbers are for the defaults at 1 A/cm².

1. **`nernst_voltage`, 1.231 V.** The minimum voltage at which water can split. It falls a little with
   temperature and rises with pressure.
2. **Activation loss, 0.280 V.** Extra voltage that drives the reaction at the electrodes. It grows with the
   logarithm of the current: steep at first, then flat. Below `i0` the formula would turn negative, so
   `np.maximum(i, self.i0)` keeps it at zero.
3. **Membrane loss, 0.101 V.** Ohm's law. Protons must cross the membrane, so a thicker or colder membrane costs
   more voltage. `conductivity` says how well it conducts.

`voltage(i)` adds them up: 1.612 V. Two more functions translate this into everyday numbers:

- `specific_energy(i)`: each hydrogen molecule needs two electrons, so energy per kilogram is
  voltage · 2 · F / (molar mass). Dividing by 3.6 million turns joules into kWh. Result: 42.9 kWh/kg.
- `efficiency_hhv(i)`: the 39.4 kWh of energy in a kilogram of hydrogen, divided by the electricity used.
  It can exceed 100 % at very low current, because the cell then also takes up heat from its surroundings.

`@dataclass(frozen=True)` means a cell is a fixed set of values. To change one, create a new cell:
`Cell(temperature=333.15)`. `__post_init__` rejects impossible values such as a negative thickness.

## Step 2: many cells in a stack (`src/pemwe/stack.py`, `matlab/wind_day.m`)

- `power_kw(i)`: number of cells · area · current density · voltage.
- `current_density(power)`: the reverse question, "I have 35 kW, what current flows?". No simple formula exists,
  because the voltage depends on the current. `brentq` (in MATLAB `fzero`) searches for the current at which
  the calculated power equals the given power.
- `hydrogen_g_s(i)`: Faraday's law. Twice the current gives twice the hydrogen.

## Step 3: fit the model to a measurement (`src/pemwe/fit.py`)

`i0` and `alpha` differ from cell to cell. `least_squares` tries values until the calculated voltages are as close as
possible to the measured ones. It searches for the logarithm of `i0`, because `i0` can range over many powers of ten.

## Step 4: when should the plant run? (`src/pemwe/dispatch.py`, `gams/dispatch.gms`)

**Given:** the electricity price and own renewable power for every hour, and the hydrogen needed that day.
**Wanted:** the power in every hour at the lowest cost.

The solver chooses four values per hour: `power`, `grid` (power bought), `hydrogen` and `on` (1 = running, 0 = off).
It must follow these rules:

| Rule | Python comment or GAMS name | In words |
|---|---|---|
| Hydrogen curve | `curve` | You cannot get more hydrogen than the cell model allows |
| Maximum load | `maxload` | At most the rated power, and zero when off |
| Minimum load | `minload` | When running, at least 10 % of rated power |
| Power balance | `balance` | Power used ≤ own renewable power + power bought |
| Demand | `target` | The hydrogen of all hours together covers the demand |

The hydrogen curve is bent, but the solver needs straight lines. `cuts()` replaces the curve with eight straight
pieces. They lie slightly below the real curve, so the plan never promises too much hydrogen.

The model is called a *mixed-integer linear program*: linear rules, and some variables (`on`) that must be 0 or 1.
In Python, `milp` hands all rules to the solver as one large matrix `a`, one row per rule and one column per variable.
In GAMS you write the rules as equations. Both give the same cost: 1,940 EUR.

## Step 5: the complete plant over time (`src/pemwe/plant.py`, `matlab/pem_plant.m`)

A real electrolyzer needs more than a stack. This model adds the equipment around it and follows it through time.

**What the plant remembers.** Ten *states* describe the plant at any moment: stack temperature, water temperature,
tank level, hydrogen pressure, the memory of three controllers, and the position of two pumps and one valve.
`_derivatives` calculates how fast each state changes. `solve_ivp` (in MATLAB `ode15s`) adds up these changes.

| Part | Rule in words |
|---|---|
| Stack temperature | Rises with waste heat, falls when the water carries heat away |
| Water loop | Takes heat from the stack and gives it to the air in the cooler |
| Tank level | Supply pump fills it; reaction, evaporation and membrane crossing empty it |
| Hydrogen pressure | Rises with production, falls when the valve opens |

**Water through the membrane** (`cell_state`). Protons drag water along (*electro-osmotic drag*). Water also moves
from the wet to the dry side (*diffusion*) and from high to low pressure. `brentq` finds the flow at which all three
balance. This also gives the water content λ, which the simple cell model assumes to be 14.

**The three controllers** (`_pi`). Each compares a measurement with its target, the *setpoint*, and corrects the
difference: proportionally (P) and with a memory of past errors (I).

| Controller | Setpoint | Acts on |
|---|---|---|
| Temperature | 80 °C | Circulation pump |
| Tank level | 0.25 m | Supply pump |
| Hydrogen pressure | 30 bar | Pressure valve |

**Read the solar day chart like this:** before sunrise nothing happens. Power rises, waste heat warms the stack to
80 °C, then the pump speeds up and holds it there. After sunset the stack cools down again.

## Step 6: how do we know it is right? (`tests/`)

- MATLAB and Python must give the same voltages.
- MATLAB and Python must give the same plant behaviour over a whole day.
- Water in must equal hydrogen plus oxygen out, and electricity must equal hydrogen energy plus heat.
- GAMS and Python must give the same cost.
- For a tiny case, a test tries every possible on/off plan and confirms that the solver found the best one.
- Impossible inputs must cause a clear error.

## Try it yourself

1. Change the temperature to 60 °C. How much more electricity does a kilogram need?
2. Make the membrane half as thick. Which of the three voltage parts changes?
3. Simulate the solar day with twice the solar power. Does the cooler still hold 80 °C?
4. Set all prices to 50 EUR/MWh. How much does planning still save?
