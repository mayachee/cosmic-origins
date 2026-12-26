# Could a detector test the 2.51 GeV example?

**Low-threshold liquid argon looks promising.** A light projectile gives a lighter nucleus more recoil energy in this mass range. The chance of seeing the signal also depends on a coupling that the cosmic abundances leave free.

![Ideal recoil counts for argon and xenon and mixing strengths probed by DarkSide](other_tests.svg)

## What stayed fixed

The [late decay calculation](late_decay.md) gives a visible baryon yield of $8.80\times10^{-11}$ for the same source coupling and 50% branching. It assigns equal masses of 2.513 GeV to two species using the measured density ratio. This is a fit. The [pion search](pion_test.md) uses the interaction that transfers baryon charge.

For elastic collisions keep the 1 GeV vector and dark coupling $g_D=0.1$ from the annihilation example. Give the species opposite unit dark charges. Choose photon mixing $\epsilon_\gamma=3.6\times10^{-6}$ to sample the gap between the early thermal contact estimate and the argon limit. This parameter differs from the CP bias in the decay. The yield calculation assumes rapid heat sharing and contains no explicit photon mixing. Reproducing it checks input consistency only.

## From mixing to collisions

At low momentum the vector couples to electric charge. The species have equal scattering probabilities, so their densities add. With reduced mass $\mu_i=m_i m_\chi/(m_i+m_\chi)$ and vector mass $m_V$,

$$
\sigma_p=4\alpha g_D^2\epsilon_\gamma^2\mu_p^2/m_V^4,\qquad
\sigma_A=\sigma_p Z^2(\mu_A/\mu_p)^2.
$$

After conversion to area, $\sigma_p=6.88\times10^{-43}$ square centimetres. A conventional spin-independent plot assumes equal nucleon couplings and coherent enhancement proportional to $A^2$. For one isotope the equivalent plotted value is $\sigma_p(Z/A)^2$ at the same density. We multiply by $0.4/0.3$ for comparison with plots normalized to 0.3 GeV per cubic centimetre. See [hylogenesis, Eqs. 8 and 12](https://arxiv.org/abs/1008.2399) and the [DarkSide-50 halo assumptions](https://arxiv.org/abs/2207.11966).

For speed $v$ in units of light speed, the maximum recoil is $E_{\max}=2\mu_A^2v^2/m_A$. With isotropic contact scattering, a fraction $\max(0,1-E_{\rm cut}/E_{\max})$ lies above a given cut. Average that fraction times speed over the halo and multiply by the number of targets, time, local number density and nuclear cross section. We use a shifted truncated Maxwell distribution with circular, Earth and escape speeds of 238, 232 and 544 km/s. We neglect nuclear form factors, detector response and backgrounds.

| Target | Highest recoil at 776 km/s | All recoils | Above 0.33 keV | Above 0.50 keV |
| --- | ---: | ---: | ---: | ---: |
| Xenon-131 | 0.666 keV | 20,581 | 474 | 27 |
| Argon-40 | 1.994 keV | 6,846 | 2,228 | 1,189 |

Counts are ideal interactions per tonne-year. The rates cross near 0.155 keV. Xenon wins below that cut. Argon wins above it until both rates vanish. The 0.33 keV comparison uses the approximate lower energy of [PandaX-4T's search](https://arxiv.org/abs/2507.11930) as an illustration. Neither detector has a sharp cut with perfect efficiency. The xenon equivalent of $1.56\times10^{-43}$ square centimetres at reference density is below the rough scale of the PandaX curve in Fig. 3. Natural isotope mixtures and halo assumptions merit a dedicated analysis.

## Testing the thermal assumption

Read the two response models in [DarkSide Figs. 7 and 8](https://arxiv.org/abs/2511.13629) near 2.51 GeV. These are approximate readings. The range spans models and has no statistical interpretation.

| Argon comparison | Equivalent cross section in square centimetres | Photon mixing, parts per million |
| --- | ---: | ---: |
| DarkSide-50 observed 90% upper limit | about $(2.7-4.5)\times10^{-43}$ | 4.3 to 5.6 |
| Chosen example | $1.86\times10^{-43}$ | 3.6 |
| DarkSide-20k projected 90% exclusion sensitivity | about $(3.5-5)\times10^{-45}$ | 0.49 to 0.59 |

The projection assumes 342 tonne-years and a two-electron threshold. It gives no discovery significance. Raising mixing to 10 parts per million gives $1.43\times10^{-42}$ square centimetres and conflicts with both observed argon curves under these assumptions.

The vector decay versus expansion criterion in Eq. 8 of the original paper converts from hypercharge mixing through $\epsilon_\gamma\simeq0.88\kappa$. For $g_*=75$ and the chosen vector mass,

$$
\epsilon_{\gamma,\rm contact}\simeq0.88(1.5\times10^{-8})\sqrt{75/10}(T/{\rm GeV})^{3/2}.
$$

At 20 GeV this gives 3.23 parts per million. At 3 GeV it gives 0.188. Equating this estimate to projected reach gives a crossover near **6 GeV**. If contact is required from 20 GeV through decay, the approximate lower edge is within projected reach. If contact is needed only at decay, weaker mixing may work. This radiation-era estimate ignores deviations in expansion rate, additional scattering and the time needed for energetic decay products to share heat. It does not establish a necessary lower bound. The key next calculation is energy transfer between two baths with separate temperatures during source decay.

## Other places to look

**Neutron stars.** For a 1.4 solar mass, 10 km star use [Eqs. 20-28](https://arxiv.org/abs/1106.4320) with velocity dispersion 220 km/s. At complete capture, each species enters at $C\simeq9.95\times10^{24}$ per second. Retaining everything for a billion years would give $3.14\times10^{41}$ per species. A conversion can instead produce an antiparticle that annihilates with a trapped particle of the other species.

As a stress test, assume full retention of conversion products and rapid annihilation. Each conversion then removes one of each species. Starting with equal numbers, $\dot N=C-(B_Y+B_\Phi)N$. For a core density of $1.4\times10^{18}$ kg per cubic metre, 10% protons, and free neutron pion rates approximated as half the free proton rates, the solution approaches $3.23\times10^{31}$ per species on a 0.103 year timescale. The sample fermion annihilation rate at that population is much faster than conversion. Capture, high momentum transfer, dense matter corrections and both species' annihilation rates need independent modeling. These examples illustrate why capture alone cannot predict the population or [heating signal](https://arxiv.org/abs/1704.01577).

**Colliders.** Use the 12 TeV quark portal for on-shell production. The 11.27 TeV low-energy pion scale integrates out the particle being produced. A visual reading of [Fig. 4, left](https://arxiv.org/abs/1411.6171) gives roughly 8 to 12 fb for the illustrated 13 TeV jet channel at a 2 TeV parent mass, 3 TeV portal and coupling 0.5. Multiply by $(1/0.5)^2(3/12)^4$ and the invisible branching fraction of 0.991. This gives roughly 0.12 to 0.19 fb or 17 to 26 events at 139 inverse femtobarns before detector effects, with a parton cut above 550 GeV. [ATLAS Table 9](https://arxiv.org/html/2102.10874v2) reports visible limits of 21 and 10 fb above 500 and 600 GeV, respectively. Different cuts, other channels, the second parent and the validity of the contact description prevent a direct exclusion claim. The 1 GeV vector is too light to decay to a pair of these dark particles. Its mixing lies below the scale of [BaBar's visible search](https://arxiv.org/abs/1406.2980).

## Reproduce

Run [other_tests.py](other_tests.py) with NumPy and SciPy, then [plot_other_tests.py](plot_other_tests.py) to rebuild the figure. Checks include halo normalization, charge balance, zero coupling, quadratic mixing dependence, the equal-rate threshold and inversion of the contact estimate. Published plot readings are inputs. This is a limited comparison with selected searches. Even an elastic scattering discovery would leave the origin of the cosmic asymmetry unresolved.
