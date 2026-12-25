"""Reproduce the illustrative examples. All particle energies are in GeV, c = 1."""
from math import exp, hypot, isclose, pi, sqrt

PROTON = 0.93827
PION = 0.13957


def bounce(x):
    """Return a/a_B, rho/rho_c and H t_B for x = t/t_B."""
    return (1 + x*x)**(1/6), 1/(1 + x*x), x/(3*(1 + x*x))


def pion(incoming, outgoing):
    total = PROTON + incoming
    if total < outgoing + PION:
        raise ValueError("Channel below threshold")
    energy = (total**2 + PION**2 - outgoing**2)/(2*total)
    return sqrt(max(0, energy**2 - PION**2))


def reconstruct(first, second):
    """Bisection on the example mass range. Assumes correctly assigned peaks."""
    e1, e2 = hypot(first, PION), hypot(second, PION)
    u, v, m = e1 + e2, e1 - e2, PROTON

    def split(s):
        return v*(s + 2*m)/(2*(s + m) - u)

    def residual(s):
        return (2*m-u)*s - 2*m*u + 2*(m*m + PION**2) - v*split(s)

    low, high = 1.0, 10.0
    if min(first, second) < 0 or u >= 2*m or not residual(low) <= 0 <= residual(high):
        raise ValueError("Outside the supported example range")
    for _ in range(65):
        mid = (low + high)/2
        if residual(mid) < 0:
            low = mid
        else:
            high = mid
    d = split(mid)
    a, b = (mid+d)/2, (mid-d)/2
    if min(a,b) <= 0 or abs(d) > m-PION:
        raise ValueError("Unphysical mass pair")
    return a, b


if __name__ == "__main__":
    print("t/t_B, relative scale, relative density, dimensionless expansion rate")
    for x in (-100, -10, -1, 0, 1, 10, 100):
        a, rho, h = bounce(x)
        assert isclose(9*h*h, rho*(1-rho), abs_tol=1e-14)
        print(x, round(a, 4), round(rho, 6), round(h, 6))
    assert bounce(0) == (1, 1, 0)
    print("Expected visible surplus", 2*10**9*1e-6)
    print("Benchmark baryon yield", 3/(256*pi**3)*2.5e-7)
    ratio = 0.120/0.0224
    mass = PROTON*ratio
    print("Observed ratio and required mass sum", ratio, mass)
    print("One-loop ratios for 6 to 1 dark flavors")
    print([round(exp(20*pi*(1/7-1/(11-2*n/3))), 2) for n in range(6,0,-1)])
    for delta in (0, 0.2, -0.2):
        y, phi = (mass+delta)/2, (mass-delta)/2
        p, q = pion(y, phi), pion(phi, y)
        print("Simulated momenta in MeV", round(p*1000,3), round(q*1000,3))
        recovered = reconstruct(p, q)
        assert isclose(y, recovered[0]) and isclose(phi, recovered[1])
    for shift in (-0.01, 0, 0.01):
        print("Shift and inferred sum in GeV", shift, sum(reconstruct(.948+shift,.645+shift)))

