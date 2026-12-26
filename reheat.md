# Can the escaping model reheat?

The [quantum oscillator calculation](quantum_cycle.md) ended in accelerated expansion with a positive energy floor. Here I test whether energy can flow into a relativistic fluid. The answer depends on whether the energy floor is permanent. Radiation dominance means more than half of the total material energy density, including the vacuum component. Curvature enters the expansion equation separately.

## A limit in the original model

I restarted at the expansion condition after 83 returns in the reference run. Densities are in units of the squared reduced Planck mass divided by the squared reference radius. The total density was about 0.817671. The floor F was about 0.560355. The field is confined to the original inner well on the expanding branch because its energy lies below the barrier and falls with expansion. Adding positive friction preserves this property.

For ordinary conversion of scalar kinetic energy, write

$$
\dot\rho_\phi+3H\dot\phi^2=-\Gamma\dot\phi^2,
\qquad \dot\rho_r+4H\rho_r=\Gamma\dot\phi^2.
$$

As long as the floor is fixed and expansion continues, conservation gives a nonincreasing total density. All other components are nonnegative. Thus

$$
\frac{\rho_r}{\rho_{\rm total}}
\le 1-\frac{F}{\rho_{\rm total}(t_{\rm entry})}
\simeq 0.315.
$$

This rules out radiation dominance for this entire class of post-entry damping rates. One run with $\Gamma=\sqrt{F/3}$ reached about 6.1 percent before dilution. The upper bound matters more than this particular numerical example.

## A different physical assumption

I split the old potential into $V(\phi)-F$ and a separate component B with pressure $-B$. Before the transition B equals F and radiation is zero. The original homogeneous equations then hold exactly. At a chosen radius A during expansion I allow B to decay into radiation. The start time and the rate are prescribed. No particle interaction or phase transition has been derived to produce them.

$$
\dot B=-Q,\qquad \dot\rho_r+4H\rho_r=Q,\qquad Q=8HB.
$$

The two exchange terms cancel in the total conservation equation. For $x=a/A\ge1$ on the expanding branch, the exact solution is

$$
B=F x^{-8},\qquad \rho_r=2F(x^{-4}-x^{-8}).
$$

Within this pair the shares become equal at $x=(3/2)^{1/4}=1.10668$. The other fields delay total radiation dominance slightly. The radiation density itself peaks at $x=2^{1/4}$ with value $F/2$. The fraction can keep growing after the density starts falling.

![Radiation and vacuum shares within the exchanging pair](reheat.svg)

The units and field parameters follow the previous note. The calculation retains the two classical fields, the conformally coupled oscillator and positive spatial curvature. It stops at the first turnaround or at ten times the selected transition radius. The assumed exchange rule applies only to expansion.

| Radius A | Transfer rate Q | First majority at a/A | Highest sampled fraction | End of numerical run |
| ---: | --- | ---: | ---: | --- |
| 5 | 8 H B | 1.112 | 94.2% | Turnaround at 15.71 |
| 10 | 8 H B | 1.108 | 98.8% | Turnaround at 61.59 |
| 10 | 4 sqrt(F/3) B | 1.252 | 99.5% | Turnaround at 78.36 |
| 10 | 3 H B | 1.503 | 72.9% | Expanding at 100 |
| 100 | 8 H B | 1.107 | 99.99% | Expanding at 1000 |

The timing matters. Radiation dilutes as roughly the fourth inverse power of the radius after production, whereas the opposing curvature term decreases as the second inverse power. A large radiation fraction by itself cannot guarantee a long era of expansion.

## A longer test with an analytic bound

A sufficient condition for continued expansion to $x=X$ follows from the closed Friedmann equation with the two exchanging components alone. Extra positive densities only help. The ratio of their combined density to the curvature contribution is $F A^2(2x^{-2}-x^{-6})/3$. Its minimum on $[1,X]$ occurs at an endpoint. It suffices that

$$
\frac{FA^2}{3}\min(1,2X^{-2}-X^{-6})>1.
$$

For illustration I chose 65 e-folds of expansion between the previous stopping point and decay onset. An e-fold is a factor e in radius. This is a free choice. I integrated the pre-transition fields, rescaling their amplitudes to resolve small residual energies. In this homogeneous calculation the total remaining density outside the exchanging pair at onset was approximately $3.34\times10^{-86}$. It cannot grow during further expansion. Scalar energy decreases by Hubble friction, the stiff density scales as the inverse sixth power, and the oscillator pressure is at least minus one third of its density.

With $X=\exp(45)$ the curvature margin exceeds $4\times10^{17}$. For $2\le x\le X$, the vacuum-to-radiation ratio is at most 1/30 and radiation is at least its value at X. Therefore

$$
\frac{\rho_r}{\rho_{\rm total}}\ge
\left(1+\frac{1}{30}+\frac{\rho_{\rm other}(A)}{2F(X^{-4}-X^{-8})}\right)^{-1}
>0.967.
$$

This bound uses a numerical initial value and analytic inequalities for subsequent expansion. It covers about 44.3 e-folds after the radius doubles. It does not establish that the physical transition waits 65 e-folds, that the modeled universe remains smooth for that long, or that a real plasma follows these equations.

## When can we call it hot?

Only under an additional equilibrium assumption can one convert the assigned radiation density to a temperature using $\rho_r=\pi^2 g_* T^4/30$ in physical units. For $g_*=106.75$ and $M_{\rm Pl}R=1000$ the peak would correspond to roughly 0.00945 reduced Planck masses, or about $2.3\times10^{16}$ GeV. This conditional estimate depends on the selected radius, particle content and thermalization hypothesis. It is not a prediction for the observed universe.

The missing physics includes a mechanism that releases the vacuum energy, scattering and thermalization, and production of the observed matter species. Specifying a radiation fluid supplies none of these mechanisms. The extension also changes the late-time behavior of the earlier solution, so permanent expansion can no longer be inferred from the old vacuum floor.

## Reproduction

Run [reheat.py](reheat.py) with Python, NumPy and SciPy from the project directory. It recomputes the earlier escape, enforces the Friedmann constraint at restarts, checks the analytic radiation history and monitors the relative constraint residual. In the A = 10 fast case two tolerances agreed on the turnaround radius to the displayed precision. The longer delayed calculation uses two tolerances and a separate bound. [plot_reheat.py](plot_reheat.py) regenerates the figure directly from the exact solution.

Background reading includes the [review of reheating and thermalization](https://arxiv.org/abs/1410.3808), [decaying vacuum and radiation](https://arxiv.org/abs/gr-qc/9707033), and [thermal energy density and degrees of freedom](https://inspirehep.net/files/0bb4d4363b9f0ca71d0dad2be11816a8). The numerical choices and results above belong to this project.
