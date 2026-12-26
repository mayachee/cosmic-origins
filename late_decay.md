# From radiation to two matter excesses

**Can one type of decaying parent account for both excesses?** In the example below the decays of one species and its antiparticle generate both excesses. A second, heavier virtual particle supplies a necessary quantum interference term in this model. A late source supplies the parents. Removing the second heavy species sets the calculated asymmetry to zero. Other theories can have different requirements.

![Calculated opposite baryon charges per entropy in the example](late_decay.svg)

The sign indicates baryon charge. Both populations have positive mass. The target for visible baryons per entropy is approximately $8.7\times10^{-11}$. The cold dark matter to baryon density ratio from the rounded Planck base cosmology fit is $0.120/0.0224=5.36$. Applying those numbers to a closed cosmology assumes late evolution close to the standard one.

## Connecting two temperatures

The [reheating experiment](reheat.md) used a very high energy scale. The [hylogenesis mechanism](asymmetry.md) needs a much cooler environment to protect the asymmetry. For this calculation I assume an equilibrated radiation bath during the intervening era, with negligible curvature at the temperatures used here. This is conditional on the long-delay version of the previous model. The bounce equations do not predict the particle parameters.

Consider a neutral, nonrelativistic scalar S of mass 6 TeV. A fraction B of its decays produce one 2 TeV parent and its antiparticle. The other decays return energy to radiation. The characteristic decay temperature is defined by matching the S width to the radiation-only expansion rate at 3 GeV. This gives a width near $1.06\times10^{-17}$ GeV. The actual decay proceeds over a range of temperatures. I begin the late calculation at 20 GeV with zero signed excess and assume earlier excesses are erased. All numerical examples below use natural units.

### Can the thermal bath supply S?

I first assumed only inverse decays from an equilibrium bath, using the entire small S decay width for detailed balance. Even with every S decay producing the heavy pair, the resulting visible yield is only about $2.06\times10^{-15}$, a factor of roughly 42,000 below the target.

I then added a collision of two light particles r into two S particles through an interaction $-g S^2r^2/4$. This new coupling is an input independent of the lifetime. For a single real bath scalar, using classical equilibrium distributions and a kinetic equilibrium approximation for the reverse term, define $x=m_S/T$ and $Y_S=n_S/s$. The reaction equation used is

$$
\frac{dY_S}{dx}=\frac{s\langle\sigma v\rangle}{Hx}(Y_{eq}^2-Y_S^2)
+\frac{\Gamma_S K_1(x)}{Hx K_2(x)}(Y_{eq}-Y_S),
\qquad
\langle\sigma v\rangle=\frac{g^2}{64\pi m_S^2}\left(\frac{K_1(x)}{K_2(x)}\right)^2 .
$$

Here $K_i$ are modified Bessel functions. For the production stage I use radiation domination and 106.75 effective degrees of freedom, starting with no S at $x=10^{-5}$. This assumes a high-temperature completion of the supply interactions. The quark portal below is used only for low-energy estimates. For the late stage I use 75 degrees of freedom and match the number-to-entropy ratio. Changes in the equation of state, the detailed thermal history of S, and possible extra production channels are uncertainties.

### What creates the visible bias?

Use the leading hierarchical expression from [Davoudiasl et al.](https://arxiv.org/abs/1008.2399), equations 3-9, and the widths in [arXiv:1411.6171](https://arxiv.org/abs/1411.6171).

$$
\epsilon\simeq\frac{(m_1/M)^4(m_1/m_2)}{256\pi^3}
\frac{|\lambda_1\lambda_2\zeta_2|}{|\zeta_1|}\sin\delta .
$$

Choose $m_1=2$, $m_2=10$ and $M=12$ in TeV, $|\zeta_1|=0.02$, other coupling magnitudes one, and maximal positive phase sine. This gives $\epsilon\simeq9.72\times10^{-7}$ per parent averaged over particles and antiparticles. The mean visible decay probability is about 0.00908, so adding or subtracting this bias leaves valid probabilities. The hidden decay dominates. The mass hierarchy is finite and the calculation is leading order. Switching off the second coupling or the phase gives zero. Reversing the phase reverses the signs.

### How much survives late entropy production?

With prompt parent decays and negligible residual rest energy in the expansion equations, use $u=\Gamma_S(t-t_i)$, $A=a/a_i$, $R=A^4\rho_r/\rho_{r,i}$ and $r_i=\rho_{S,i}/\rho_{r,i}$. Then

$$
\frac{dR}{du}=r_i A e^{-u},\qquad
\frac{dA}{du}=A(T_i/T_D)^2\sqrt{R/A^4+r_i e^{-u}/A^3}.
$$

The thermal bath receives the decay energy under the assumption of rapid sharing and annihilation. With negligible subsequent charge transfer and entropy growth factor $D=R_f^{3/4}$,

$$
Y_{B,\rm vis}=\frac{2B\epsilon Y_{S,i}}{D},
\qquad Y_{B,\rm dark}=-Y_{B,\rm vis}.
$$

The signed numerical integration checks this identity. It counts both members of each emitted pair. The table varies the collision coupling and keeps B at 50 percent in the third column.

| Collision coupling g | Initial S yield at 20 GeV | Final visible yield | B needed for target |
| ---: | ---: | ---: | ---: |
| 0 | 1.06e-9 | 1.03e-15 | Impossible |
| 1.0e-6 | 2.96e-5 | 2.68e-11 | Impossible |
| 1.5e-6 | 6.66e-5 | 5.53e-11 | 78.6% |
| 2.0e-6 | 1.18e-4 | 8.80e-11 | 49.4% |
| 2.5e-6 | 1.83e-4 | 1.21e-10 | 36.0% |

The highlighted example in the figure uses $g=2\times10^{-6}$ and $B=0.5$. The comoving entropy grows by about 30 percent. Inputs were explored to find agreement. A separate sensitivity test fixes $r_i=0.04$ and fits B to 56.2 percent. With that initial abundance, losing more than about 44 percent of the net charge would defeat even B = 1. The optional washout term in the script is a stress test, not a computed collision integral. The original paper's approximate transfer bound gives a scale near 37 GeV for these couplings.

## How much dark mass is needed?

If a stable Y and a stable scalar $\Phi$ each carry baryon charge -1/2 and one of each survives per visible baryon, with negligible matched pairs left, the required mass sum is

$$
m_Y+m_\Phi\simeq m_p\frac{\Omega_c}{\Omega_b}\simeq5.03\ {\rm GeV}.
$$

The equal-mass illustration gives 2.51 GeV each. The measured density ratio fixes this sum. It remains to explain the masses independently. The script includes an illustrative annihilation check for Y between 50 and 10 MeV. Using a 1 GeV mediator and dark coupling 0.1 gives a minority-to-majority ratio suppression factor of about 2.4e-5. At 0.05 it is about 0.51. This estimate assumes radiation domination, constant degrees of freedom, negligible inverse production and a fixed net yield. A full two-species relic calculation, experimental limits, dark heating, lifetime constraints and a microscopic origin for the chosen interactions remain open.

## Reproduce and compare

Run [late_decay.py](late_decay.py) with Python 3, NumPy and SciPy. Run [plot_late_decay.py](plot_late_decay.py) to redraw the example. The solver checks charge conservation, a zero phase, a missing second coupling, reversed phase, the entropy identity and tighter tolerances. The target values come from [Planck 2018](https://arxiv.org/abs/1807.06209) and the [baryon yield conversion](https://doi.org/10.1088/1674-1137/ac3411). A related experimental test is [dark matter induced nucleon decay](https://arxiv.org/abs/2511.18722). These sources do not establish this particular set of parameters.
