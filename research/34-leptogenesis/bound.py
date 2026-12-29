"""Reproduce Step 34 by calling the Step 33 background solver."""
import sys
from pathlib import Path
from math import pi, isclose
from scipy.optimize import brentq
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '33-reheating'))
from reheating import evolve, c, YB, mx

v = 174.0
delta_m = 0.05e-9  # GeV
bound = 3 * mx * delta_m / (16 * pi * v**2)
def fraction(scale):
    return c * evolve(scale)[5] * bound / YB

crossing = brentq(lambda scale: fraction(scale) - 1, 1e6, 1e7)
assert isclose(fraction(crossing), 1, rel_tol=1e-9)
assert isclose(fraction(1e6), 0.28290728, rel_tol=1e-6)
print("Optimistic absolute bias limit", bound)
for scale in (1e6, crossing, 4e6):
    print("Decay scale in GeV, maximum fraction of target", scale, fraction(scale))
