"""One synthetic 24-hour case shared by the examples and tests."""

import numpy as np

from pemwe import Plant

HOURS = np.arange(24)
PLANT = Plant(power_mw=10)
# Made-up profiles: cheap power at midday, expensive power in the evening.
PRICE = np.array([62, 58, 55, 54, 57, 68, 85, 98, 90, 66, 45, 28,
                  18, 15, 22, 40, 64, 96, 124, 131, 112, 92, 78, 68.0])
RENEWABLE = 7 * np.clip(np.sin((HOURS - 6) / 12 * np.pi), 0, None)
DEMAND_KG = 2200.0
