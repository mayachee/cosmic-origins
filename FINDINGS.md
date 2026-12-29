# What did the investigation find?

[Overview](README.md) · [Derivation and assumptions](research/49-consistency/) · [Output log](research/49-consistency/results.txt)

## Why a heavier parent alone cannot rescue the example

Imagine spending the same fixed energy on twice as heavy particles. There are half as many available to decay. In the hierarchical approximation used in this project, the largest possible asymmetry per decay doubles. The two changes exactly cancel in the upper bound.

Let E denote the energy in nonrelativistic parents per unit final entropy. At fixed E, the parent yield is E/M. Let μ be the effective light-neutrino mass contribution, v the assumed Higgs expectation value, c the baryon conversion factor and η the fraction of the excess that survives. In the project's equal-channel normalization,

$$
|Y_B| \le c\eta\,\frac{E}{M}\,\frac{3M\mu}{32\pi v^2}
=\frac{3c\eta E\mu}{32\pi v^2}.
$$

Only the explicit parent mass cancels. Changing the lifetime, energy reservoir, couplings or survival efficiency can change the answer. The approximation also assumes a hierarchy among the heavy masses. The numerical mass sweep in the log checks the algebra with the other factors held fixed.

### Which part is established physics?

The two scalings have published precedents. For example, [this study of nonthermal leptogenesis](https://arxiv.org/pdf/2311.05824) gives an inverse parent mass in the particle-dominated yield in Eq. 13 and a linear parent mass in the decay bound in Eq. 25. [Davidson and Ibarra](https://arxiv.org/abs/hep-ph/0202239) derive a related bound. Different channels and conventions give different coefficients. This project builds its own coefficient from the [two-sector example, Eqs. 2.3 and 2.4](https://arxiv.org/pdf/1101.4936).

### What the project adds

It connects the [reheating calculation](research/33-reheating/), the [phase and decay fit](research/43-phase/) and the [last consistency test](research/49-consistency/) in a reproducible example. At the original reheating parameter of 10⁶ GeV, even perfect survival would require at least 0.35347 eV in this simplified interpretation. The original fit implies 0.47630 eV.

Assigning the entire [Planck 2018 plus BAO mass-sum limit](https://arxiv.org/abs/1807.06209) of 0.12 eV to one direction gives a deliberately generous ceiling of 0.12 / 0.35347 ≈ 33.95% of the target. The 95% limit depends on the late-time cosmology. The test assumes no additional cancellation in the neutrino mass and neglects running. It cannot exclude other mechanisms for producing matter.

### Why three successful fits still leave the mechanism open

| Assumed angle | Fitted reheating parameter | Time to settle within 1%, in e-folds |
| --- | ---: | ---: |
| 15° | 14.15 million GeV | 29.65–34.46 |
| 24.64° | 9.33 million GeV | 15.43–17.72 |
| 35° | 7.51 million GeV | 10.32–11.70 |

The three fits use a light mass scale of 0.05013 eV motivated by [neutrino oscillations](https://arxiv.org/abs/2410.05380). Each row changes other couplings too. The settling test follows a homogeneous field and does not repeat the spatial probability calculation. The most useful independent test would constrain the couplings or the reheating history without using the observed baryon abundance to fit them.

## A second result about timing

[Step 48](research/48-bounce/) gives an exact ratio of three between early and late displacements at a particular field mass and for equal-duration force histories. This ratio compares positions. The velocity also contributes to the final sign. The same position ratio can occur in static space, which makes it a useful solver check and a poor test for a cosmic bounce.

No priority claim is made for these results. The studies are educational calculations and have not undergone independent peer review.
