"""Compute one-loop threshold mixing and rerun the thermal relic model.
Use GeV throughout except for cross sections in cm^2. See README.md.
"""
import csv
from math import expm1, isclose, log1p, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

from model import ALPHA, GREF, MV, run, sigma_argon

OUT = Path(__file__).resolve().parent
M1 = 2000.0  # hypothetical charged messenger, not the baryogenesis parent
ELECTRIC = sqrt(4 * pi * ALPHA)
BIAS = 8.9634439228133e-5  # one calibration from the previous study
GAPS = (1., 2., 6., 10., 12., 20.)
COUPLINGS = (GREF, .06)


def loop(m1, m2, gd):
    """Signed threshold contribution, one unit charge per color singlet Dirac fermion."""
    return ELECTRIC * gd / (6*pi**2) * log1p((m2-m1)/m1)


def loop_integral(m1, m2, gd, q2):
    """Vacuum polarization below threshold. q2 is signed Minkowski momentum squared."""
    if q2 >= 4*min(m1, m2)**2:
        raise ValueError("Above pair threshold")
    def integrand(x):
        u = x*(1-x)
        return u*log1p((m2-m1)*(m2+m1)/(m1*m1-q2*u))
    return ELECTRIC*gd/(2*pi**2)*quad(integrand, 0., 1., epsabs=1e-18)[0]


def gap(eps, gd):
    return M1 * expm1(6*pi**2*eps/(ELECTRIC*gd))


def save(name, rows):
    with (OUT/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    forward, inverse, checks = [], [], []
    for g in COUPLINGS:
        assert loop(M1, M1, g) == 0.
        for d in GAPS:
            m2 = M1 + d
            eps = loop(M1, m2, g)
            integral = loop_integral(M1, m2, g, 0.)
            assert isclose(integral, eps, rel_tol=1e-12)
            assert isclose(-loop(m2, M1, g), eps, rel_tol=1e-12)
            assert isclose(loop(3*M1, 3*m2, g), eps, rel_tol=1e-12)
            assert isclose(gap(eps, g), d, rel_tol=1e-12)
            on_shell = loop_integral(M1, m2, g, MV**2)
            assert abs(on_shell/eps-1) < 6e-8
            trial = run(eps, BIAS, g=g)
            assert max(trial['energy_residual'],trial['charge_residual']) < 2e-6
            forward.append(dict(m1_GeV=M1,m2_GeV=m2,gap_GeV=d,
                                relative_loop_check=abs(integral/eps-1),
                                relative_timelike_shift=on_shell/eps-1,**trial))
            print("g, gap, epsilon, argon, YB, ratio:",g,d,eps,trial['sigma_Ar_cm2'],
                  trial['YB'],trial['ratio'])
            if d in (1., 10., 20.):
                other = run(eps, BIAS, g=g, method='BDF', tol=2e-9)
                check = dict(gD=g,gap_GeV=d,
                             relative_YB_diff=abs(other['YB']/trial['YB']-1),
                             relative_ratio_diff=abs(other['ratio']/trial['ratio']-1))
                assert max(check['relative_YB_diff'],check['relative_ratio_diff'])<1e-5
                checks.append(check)
        for label, cross_section in [('illustrative_low',4e-45), ('illustrative_high',6e-45),
                                     ('previous_normalization',1.86e-43)]:
            eps = sqrt(cross_section / sigma_argon(1.,g))
            inverse.append(dict(case=label,argon_cm2=cross_section,gD=g,eps=eps,
                                gap_GeV=gap(eps,g),relative_gap=gap(eps,g)/M1))
        print("Gap required for mixing 3.6e-6 (GeV):",gap(3.6e-6,g))
    save('predictions.csv', forward)
    save('inverse.csv', inverse)
    save('checks.csv', checks)
    print("All numerical checks passed.")


if __name__ == '__main__':
    main()
