# Could Super-Kamiokande see the shared-origin benchmark?

For the [late decay example](late_decay.md), the expected signal is about **0.00027 charged-pion interactions before cuts** in 484 kiloton-years of water. This order-of-magnitude estimate makes a null result unsurprising. A detector observation of the particles and evidence for their early history would still be separate questions.

![Pion momentum and exposure comparison](pion_test.svg)

## Kinematics

The assumed masses are equal, $m_Y=m_\Phi=2.51322$ GeV. The [two-body calculation](evidence.md) gives the same pion for both $Y+p\to\bar\Phi+\pi^+$ and $\Phi+p\to\bar Y+\pi^+$, with the dark particles incident on free protons at rest. The two-body energy and momentum are

$$
E_\pi=\frac{(m_p+m_i)^2+m_\pi^2-m_f^2}{2(m_p+m_i)},\qquad
p_\pi=\sqrt{E_\pi^2-m_\pi^2}.
$$

| Quantity | Prediction with the rounded input masses |
| --- | ---: |
| Total pion energy | 813.6 MeV |
| Kinetic energy | 674.0 MeV |
| Momentum | 801.5 MeV/c |
| Momentum for ordinary proton decay to a neutrino and charged pion | 458.8 MeV/c |

Nuclear binding, motion, charge exchange, absorption and detector reconstruction change what the detector sees. A different dark mass split changes the momenta. Neither process has been observed.

## Interaction and rate estimate

Assume the first-generation right-handed neutron portal in [Bell et al., Eq. 1](https://arxiv.org/pdf/2511.18722#page=2), with Y denoting their fermion. Tree-level matching in the convention of this example gives

$$
\Lambda^{-3}=\left|\sum_{a=1,2}\frac{\lambda_a^*\zeta_a}{M^2 m_{X_a}}\right|.
$$

Use masses 2 and 10 TeV, M = 12 TeV, portal couplings 1 and 1, hidden couplings 0.02 and 1, relative phase 90 degrees. The terms add in quadrature. This gives $\Lambda\simeq11.27$ TeV. I neglect running, threshold corrections and any extra operators. The amplitude-squared suppression relative to 1 TeV is about $4.87\times10^{-7}$. The cosmological mass ratio alone cannot fix the rate.

**How the rate was estimated.** Instead of applying the cross sections for a 1 GeV incident particle unchanged, I matched the four-momentum transfer using the neutral-pion kinematics. At equal benchmark masses the neutron channel has $q^2=-0.6293$ GeV squared. At reference incident mass $m_0=1$ GeV the same pion momentum requires a final mass of about 0.788 GeV. Thus the two readings are at opposite splittings of about 0.212 GeV in [Bell et al., Fig. 3](https://arxiv.org/pdf/2511.18722#page=4). At reference scale 1 TeV I read the neutron rates as roughly $s_Y=3.3\times10^{-40}$ and $s_\Phi=1.25\times10^{-39}$ cubic centimeters per second. These are visual estimates. The paper notes a change of form-factor input near $q^2=-0.65$ GeV squared. No precision or confidence interval is assigned to these readings.

Here is the zero-velocity rescaling used in the code. The two-body rate is proportional to $p_\pi\overline{|\mathcal M|^2}/[m_i m_N(m_i+m_N)]$. With a single chiral operator, the mass term of the fermion spin sum vanishes between opposite projectors. The spin-summed squared amplitude is linear in the dark fermion four-momentum, which contracts a common vector J determined by the nucleon and pion. The incoming fermion brings an extra spin average of 1/2. At fixed q the fermion momenta are $m_i(1,\mathbf0)$ for incoming Y and $m_i(1,\mathbf0)+q$ for outgoing anti-Y. Therefore, writing $k=(m_N+m_0)/(m_N+m_i)$, the neutron rates before scale suppression are

$$
s_Y'=k s_Y,\qquad s_\Phi'=k\left[2s_Y+\frac{m_0}{m_i}(s_\Phi-2s_Y)\right].
$$

Multiply both by approximately two for protons by isospin and by $(1\,\mathrm{TeV}/\Lambda)^6$. The estimated charged rates are $1.8\times10^{-46}$ for incident Y and $4.9\times10^{-46}$ for incident scalar, in cubic centimeters per second. At fixed fermion normalization, the positive spin density implies $|\mathbf J|\le J^0$. Taking the extremes of $q\cdot J/J^0$ gives a consistency range of about 0.00018 to 0.00027 raw events. This checks the relative spin factors only. It excludes uncertainty in the common normalization, nuclear physics and astrophysics.

## What the numbers mean in water

Assume a local mass density of 0.4 GeV per cubic centimeter, all in the two species with equal number densities. Each has about 0.0796 particles per cubic centimeter. The mean interaction rate per proton is the sum of the two products of number density and velocity-weighted cross section. It is about $1.7\times10^{-39}$ per year. This corresponds to a mean waiting time of roughly $6\times10^{38}$ years per proton in that assumed environment.

Water has roughly $3.34\times10^{32}$ protons per kiloton. Applying the free-proton rate to all ten protons per molecule gives the following results for 484 kiloton-years. Counting just the two hydrogen protons gives about 0.000054 raw interactions.

| Assumed signal efficiency | Expected events |
| --- | ---: |
| 100% before any cuts | 0.00027 |
| 30% illustrative | 0.000082 |
| 10% illustrative | 0.000027 |

The two efficiency examples are sensitivity tests. A dedicated simulation would be needed for a measured acceptance at this momentum. With Poisson statistics the probability of at least one interaction before cuts is about 0.027%. One mean interaction takes about 1,800 megaton-years at the assumed rate. An ideal experiment with this exposure, zero background, perfect efficiency and no events would reach about 2.50 TeV as a one-sided 90% lower limit. This idealization is separate from the actual data. The plotted scale scan holds the masses fixed and does not refit early-universe production.

## Comparison with data

[Super-Kamiokande, Physical Review D 113 (2026)](https://doi.org/10.1103/gwc6-55bg) reports no significant signal in its ordinary pion-plus-neutrino searches. Its 90% lower limit of $3.5\times10^{32}$ years for the charged mode assumes a different momentum spectrum. The exposure is useful for estimating counts. The published lifetime limit cannot be applied directly here.

[The dedicated dark matter reinterpretation](https://arxiv.org/pdf/2511.18722#page=7) used the earlier 172.8 kiloton-year sample and found sensitivity around 1 TeV for GeV masses. Its Fig. 5 uses a different mass sum of about five proton masses. The 11.27 TeV example is well beyond that analysis's sensitivity. This comparison is qualitative. I did not derive a new confidence limit from the 484 kiloton-year data or check every possible constraint on the model.

Run [pion_test.py](pion_test.py) for results and consistency checks, then [plot_pion_test.py](plot_pion_test.py) for the figure. These scripts import the previous benchmark and use its Python dependencies.
