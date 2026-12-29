# Step 36 · Can the vacuum choose the CP phase?

**A field can select a nonzero phase locally, even when the underlying equations treat matter and antimatter symmetrically. The two lowest-energy states give opposite biases. The model predicts neither which one we occupy nor the absolute bias from symmetry alone.**

![Equal-depth minima and the fraction of the required excess](vacuum.png)

Imagine a ball balanced on a hill between two identical valleys. Cooling changes the shape of the hill. Once the ball settles into a valley it has a definite location, but neither valley is lower. The two valleys in the diagram make opposite predictions about which kind of matter survives. The analogy illustrates the choices. The calculation assumes the field tracks a minimum and does not simulate its motion.

## 1 · From a symmetric potential to a sign

CP combines particle–antiparticle exchange with a spatial reflection. Introduce a real field S that changes sign under CP. Write s = S/f for the field in units of its cold vacuum magnitude f. Take the following illustrative effective potential, with positive energy scale V₀ and critical temperature T_c.

    V(s,T) / V₀ = (s² − 1)² + 2 (T/T_c)² s²

The potential is even in s. Differentiating with respect to s gives

    V′/V₀ = 4s [s² − 1 + (T/T_c)²]
    V″/V₀ = 4 [3s² − 1 + (T/T_c)²].

Above T_c the sole minimum is s = 0. At equality it is quartic. Below T_c two minima appear at s = ±√[1 − (T/T_c)²], with identical potential and positive curvature. At zero temperature they become ±1. This is a mean-field example of spontaneous symmetry breaking. It does not derive the potential from a microscopic theory.

## 2 · How a phase enters the decay

Keep the simplified equal visible and dark channels of [Step 35](../35-symmetry/). In a real positive heavy-mass basis, take a real nonzero common first coupling a and a field-dependent second coupling

    y₂(s) = λ₂(s) = h + i k s,   with h and k real.

The transformation s → −s sends the coupling to its complex conjugate. The assumed interaction with its Hermitian conjugate is CP symmetric before selecting a vacuum. With distinct positive Majorana masses, a useful CP-odd test in this basis is Im[(Y†Y)₁₂²] = 8 a² h k s for the two identical rows of Y. It vanishes at s = 0 and changes sign between branches. A complex number alone would not establish physical CP violation.

Applying the [two-sector source formula, Eqs. 2.3–2.4](https://arxiv.org/pdf/1101.4936#page=8) to a slowly varying background gives

    ε_L = ε_D = C Im[(h + i k s)²] = 2 C h k s
    C = (3/32π) (M₁/M₂).

Both sources vanish when h or k is zero even in the broken phase. The cold phase is ±arctan(k/h) for positive h and k. Only the added choice h = k produces ±45°. Changing k/h changes the angle while preserving CP in the underlying interaction. Changing both couplings together changes the bias without changing the angle.

In our convention a positive lepton source gives negative B − L, so the negative-s branch favors ordinary baryons for h,k > 0. This is a label for the plotted signs. Equal source magnitudes need not survive subsequent charge transfer, washout or dark oscillations.

## 3 · Does the transition occur early enough?

Use [Step 33’s temperature history](../33-reheating/history.csv) for a decay scale of 10⁶ GeV and assume prompt tracking of the minima. The bath first heats up and then cools. The fraction of the parent population that decays between u and u + du is exp(−u) du, where u is elapsed time in parent lifetimes. The fraction of the cold source retained on a coherent branch is

    A(T_c) = ∫ exp(−u) √max[0, 1 − (T(u)/T_c)²] du,    0 ≤ u < ∞.

Using the magnitude at each instant gives the largest possible net bias for this thermal history and these couplings. The integral weights decays, not the amount of time spent cold. The required magnitude from Step 33 is 3.484 × 10⁻⁴. At M₂ = 10 M₁ and h = k = 0.40/√2, the maximum cold magnitude is 4.775 × 10⁻⁴.

| Critical temperature | Cold source retained | Maximum fraction of required bias |
|---|---:|---:|
| 500,000 GeV | 6.21% | 8.50% |
| 1 million GeV | 54.8% | 75.1% |
| About 1.316 million GeV | 73.0% | 100% |
| 2 million GeV | 88.6% | 121.4% |

This is an illustrative threshold for the **temperature at which symmetry breaks**. Step 34 varied the **decay rate scale** in another model. The two numbers answer different questions. Exceeding 100% would overproduce the asymmetry in a single branch with no other effects. Tuning T_c to reproduce the target is a fit.

## 4 · A quantitative test of sign selection

Let p be the share of the total absolute source weight that belongs to the matter-favoring branch. This is a weighted share of decays, not necessarily a geometric volume fraction. Assume equal subsequent efficiencies and compare globally integrated charges. Then

    Signed baryon yield / target = (2p − 1) × 2 C h k A / |ε_required|.

At p = 1/2 the global source cancels even when the local effects are large. At T_c = 2 million GeV, reproducing the target with these couplings needs p ≈ 0.912. Localized opposite domains are not erased by simple arithmetic. Whether they mix, whether domain walls persist and which region is observable require a spatial model.

An exactly CP-symmetric ensemble with CP-symmetric evolution assigns equal probability to each history and its conjugate. Their signed asymmetries sum to zero. A particular region can still have a nonzero sign. Explaining the sign across our observable region requires a dynamical account of domain formation and survival. In the benchmark the hot bath exceeds T_c, so a branch selected before reheating cannot simply be assumed to survive restoration.

## 5 · Checks and scope

Run from this directory with Python, NumPy, SciPy and Matplotlib.

```sh
python vacuum.py
python verify.py
```

The [main calculation](vacuum.py) integrates a shape-preserving interpolation in log time over 241 trial temperatures. The Step 33 table covers u = 10⁻¹¹ to 50. Omitted decay weight is less than 1.1 × 10⁻¹¹. A displayed zero at the smallest temperature is a numerical truncation. The [second calculation](verify.py) solves the energy and source equations directly in log scale factor, neglecting negligible spatial curvature during reheating. The threshold estimates differ by less than 1 GeV. That agreement tests numerical consistency only. See [results](results.txt), [checks](checks.txt) and the [scan](thermal-scan.csv).

The scenario treats S as a spectator, neglects changes to expansion, branch dynamics, additional decay channels, washout and backreaction, and uses leading hierarchical decay rates. The field-dependent coupling is an effective interaction. A microscopic completion would need to control higher operators and the range of validity of this approximation. The dark particle and a shared cosmological origin remain unconfirmed.

For published context see [spontaneous CP violation and leptogenesis](https://arxiv.org/abs/1304.0921) and [two-sector leptogenesis](https://arxiv.org/abs/1101.4936). The potential, thermal tracking prescription and numerical examples here are our illustrative choices.
