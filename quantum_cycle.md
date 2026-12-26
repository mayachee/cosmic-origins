# Can a quantum field end the cycles?

A finite semiclassical experiment on the [oscillating scalar model](oscillations.md) gives a conditional yes. Starting with zero velocity for the original oscillating field, one resonant oscillator changed the expansion enough to end the cycles. The control with only its instantaneous ground energy in the gravitational equations kept cycling for the full test. The new field, mass, size scale and initial state are modeling choices. This is a calculation about a hypothetical closed universe.

![Occupation and radius histories in the model](quantum_cycle.svg)

## What changed

Keep the two classical fields, their potential, positive spatial curvature and free-field momentum. Add a third real scalar of mass m with conformal coupling to curvature. Gravity sees the mean energy and pressure of a finite set of its oscillators. Define R as the unperturbed minimum physical radius, $L=M_{\rm Pl}R$ using the reduced Planck mass, and $\mu=mR$. The main example uses $L=1000$ and $\mu=0.76$ chosen near the center of a resonance. Time is in units of R, the radius in units of R, energy densities in units of $M_{\rm Pl}^2/R^2$, and $c=\hbar=1$.

With $d\eta=dt/a$, primes denoting conformal derivatives, the rescaled modes satisfy

$$
u_j''+\omega_j^2u_j=0,\quad \omega_j^2=j^2+\mu^2a^2,\quad j=n+1.
$$

Each shell has degeneracy $j^2$ on the unit three-sphere. The main calculation retains only the spatially uniform mode $j=1$. Set $u_j=1/\sqrt{2\omega_j}$ and $u_j'=-i\omega_j u_j$ at the initial minimum. This is the instantaneous ground state for these variables. Its instantaneous mean occupation is $N_j=E_j/\omega_j-1/2$, with $E_j=(|u_j'|^2+\omega_j^2|u_j|^2)/2$. This diagnostic depends on the choice of oscillator basis.

First hold the old geometry fixed. Evolve two real initial conditions for one period P. The mode matrix has determinant one. A trace of magnitude above two gives exponential amplification along one direction. The two numerical roots of trace = -2 bracketing the chosen mass are 0.713394 and 0.813339. At 0.76 the trace is -2.007826, giving an amplitude multiplier magnitude 1.092465. This band describes the reference geometry. The changing geometry can detune the resonance.

## Coupled evolution

Put $C=1/(2\pi^2 L^2)$. The finite oscillator Hamiltonian and the derivative with respect to volume give

$$
\rho_q=\frac C{a^4}\sum_j j^2 E_j,\quad
p_q=\frac C{3a^4}\sum_j j^2(E_j-\mu^2 a^2|u_j|^2).
$$

Using $E_j'=\mu^2 a a' |u_j|^2$ gives the continuity equation. In the cosmological equations add $\rho_q$ to the total density and $-(\rho_q+p_q)/2$ to the evolution of H. Solve the initial Friedmann constraint for the minimum radius near one. No velocity kick is applied. The control replaces $E_j$ and $|u_j|^2$ in gravity by $\omega_j/2$ and $1/(2\omega_j)$, preserving the initial stress and its conservation law. The optional difference prescription subtracts these contributions from both density and pressure. Neither prescription provides renormalization of a full quantum field.

| Mass parameter | Subsequent minima | Outcome within 120.5 reference periods |
| ---: | ---: | --- |
| 0 | 120 | Still cycling |
| 0.70 | 120 | Still cycling |
| 0.72 | 120 | Still cycling |
| 0.74 | 92 | Sustained expansion |
| 0.76 | 83 | Sustained expansion |
| 0.78 | 91 | Sustained expansion |
| 0.80 | 120 | Still cycling |
| 0.90 | 120 | Still cycling |
| 0.76, control | 120 | Still cycling |

In the main run, the mean occupation at return 10 was about 1.01. At return 50 it was about 1,734 and at return 83 about 304,000. At return 28 the excitation density first exceeded the earlier imposed kinetic change of $0.002^2/2$ when sampled at minima. Equal energy densities do not imply equal pressures or identical trajectories. There is no inferred universal escape threshold.

The stopping condition uses the [potential well argument](oscillations.md). While expanding inside $|z|<1$ with classical scalar energy below $V(1)$, the field stays trapped. Once $a>\sqrt{3/V(0)}\simeq2.314$, the positive energy floor prevents a turnaround. The oscillator contribution is nonnegative. Even with the finite difference prescription the excitation energy is nonnegative for a normalized mode. The main run reaches the boundary moving outward at $t/P\simeq84.816$ after 83 additional minima. Returns need not be exactly P apart. No claim about eventual escape follows for runs stopped by the time limit.

## Checks and limits

- Tightening the relative integration tolerance from 2e-11 to 2e-12 kept 83 returns. The tighter run's maximum absolute Friedmann residual was below 8e-11 and its mode normalization error below 8e-10. The peak sampled energy fraction was about 0.78 percent.
- At fixed dimensionless mass, changing L to 300, 3000 and 10000 gave 69, 98 and 114 returns respectively. These are different choices of physical scales. The difference prescription gave 86 returns for both one shell and the first four shells. This small test cannot establish convergence over all modes.
- The initial state is symmetric under time reversal with complex conjugation and a reflection of the free field. The geometry therefore has a mirrored history at negative times. No past-eternal sequence ending in a unique forward transition is established.
- A single squeezed mode can have large stress fluctuations. The mean source approximation ignores those fluctuations. The equations also admit a classical ensemble interpretation for these Gaussian second moments, so the calculation does not distinguish a uniquely quantum trigger.
- Pure oscillator states evolve unitarily in this approximation. They do not thermalize. In the main run the oscillator density at the escape boundary was about 0.0011 compared with a potential floor of 0.5604. Since $p_q\ge-\rho_q/3$ in the unsubtracted model, the oscillator density falls at least as fast as $a^{-2}$ during subsequent expansion. Turning these excitations into radiation alone would leave the positive floor dominant. A realistic hot era would require an additional energy-transfer mechanism and a change to the late potential.

## Reproduction and references

Run [quantum_cycle.py](quantum_cycle.py) with Python 3, NumPy and SciPy, then [plot_quantum_cycle.py](plot_quantum_cycle.py) to regenerate the figure. The following optional runs reproduce the extra rows and scale checks from this folder.

~~~python
from quantum_cycle import evolve
for mu in (.72,.74,.78,.80):
    evolve(mu=mu)
for L in (300,1000,3000,10000):
    evolve(L=L,tol=3e-12,periods=160.5)
~~~

Related literature treats [parametric amplification in oscillating cosmology](https://arxiv.org/abs/1403.0818), [quantum stability of compact oscillating universes](https://arxiv.org/abs/1907.04029) and [renormalized stress tensors in FLRW](https://arxiv.org/abs/1104.5562). The numerical examples here use the potential and assumptions specified in this project.
