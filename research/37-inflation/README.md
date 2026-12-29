# Step 37 · Could inflation spread a single choice across our sky?

**Yes, geometrically, for the initial size assumed here.** The harder part is preserving a common sign when the universe heats up. A brief return to a symmetric potential can weaken the original field by many orders of magnitude. Its survival depends on how quickly the field responds and how strong the fluctuations are.

![Region size and damping of the field](inflation-memory.png)

## 1 · How much expansion would one region need?

In [Step 36](../36-vacuum/) two equally deep minima of the field favor opposite particle excesses. Suppose one sign already fills a region of initial physical radius 1/H_I, using the vacuum density scale H_I = 0.495 GeV from [Step 33](../33-reheating/). This is about 4 × 10⁻¹⁴ cm. It is a chosen coherence length, distinct from the instantaneous Hubble radius at the entrance to the closed geometry. We assume the region follows expansion, with its boundary at a fixed comoving distance and no new sign changes during inflation.

Use c = ℏ = 1. An e-fold multiplies all lengths by e. With N e-folds, this region's radius today would be

    R_patch = exp(N) × (s_e/s₀)^(1/3) / H_I.

Here the entropy factor D = (s_e/s₀)^(1/3) is 6.53 × 10²² and includes expansion during reheating. As a reference for the observable scale we integrate the usual hot-universe particle horizon in a radiation, matter, curvature and cosmological-constant background. This excludes any extension of the causal past through inflation or a bounce. It is a radial distance today, not the size of the whole universe.

    H₀ R_obs ≈ ∫₀¹ da / √(Ωᵣ + Ωₘ a + Ωₖ a² + ΩΛ a⁴) = 3.181.

We take H₀ = 67.4 km/s/Mpc, Ωₘ = 0.315, Ωᵣ = 0.000092, Ωₖ = −0.001 and ΩΛ fixed by closure. This approximate radius is 46.1 billion light years. The small negative curvature parameter is an illustrative choice inherited from Step 33.

    N_required = ln(H_I R_obs / D) ≈ 44.27
    N_example  = 46.56
    R_patch / R_obs = exp(N_example − N_required) ≈ 9.90.

The figure uses concentric circles for the two radii. The observer must be sufficiently far from a boundary. If the initial patch was only one hundredth as large, it would reach just 0.099 of the required radius. At the fitted expansion the minimum centered initial radius is 0.101/H_I. The ratio is conditional on the previous curvature fit and the initial size. It is not an independent measurement of inflation.

## 2 · Could the hot bath erase the common choice?

The Step 36 reference temperature for symmetry breaking, T_c ≈ 1.316 million GeV, was fitted to a target bias under rapid tracking. We hold it fixed to test the consequences of finite response time. This changes the dynamics and does not preserve the old abundance fit automatically.

At the Step 33 decay scale of 1 million GeV the bath peaks at 14.84 million GeV. It goes above T_c for 0.0860 parent lifetimes, or 3.99 × 10⁻²⁰ seconds. At the downward crossing 91.76% of the parents have yet to decay. A hot equilibrium minimum at zero does not imply instantaneous erasure of the field.

Write u = Γt, s = S/f, and κ for a constant relaxation coefficient divided by the parent decay width Γ. As an illustrative overdamped response to the Step 36 potential take

    ds/du = −κ s [s² + (T/T_c)² − 1].

Start at |s| = 1 when the bath heats through T_c. This maximizes the retained amplitude for entry values up to unity. During the hot interval r = (T/T_c)² − 1 ≥ 0. Integrating the logarithmic derivative proves

    ln |s_out/s_in| = −κ ∫(s² + r) du ≤ −κ J
    J = ∫ r du ≈ 0.08696.

| κ | Remaining amplitude at cooling | Upper bound |
|---:|---:|---:|
| 1 | 85.52% | 91.67% |
| 10 | 34.98% | 41.91% |
| 100 | 0.0164% | 0.0167% |

These are percentages of initial field amplitude. No probabilities or percentages of surviving matter are inferred. For any finite κ and finite duration, a nonzero solution of this smooth deterministic first-order equation keeps its original sign, however small the amplitude becomes. Real fluctuations can dominate a tiny remnant. A model for noise, spatial gradients, inertia and domain wall motion is required to infer a probability of sign reversal. We have not derived κ or the initial common sign.

## 3 · Could the regions coordinate again if all memory vanished?

For a complete reset with no other correlated source, integrate the largest distance a light signal could travel from cooling until 99% of parents have decayed. Write b = a/a_end. The distance scaled to today, divided by the same observable radius, is

    R_signal / R_obs = D/(Γ R_obs) ∫[u_cool, ln(100)] du/b(u)
                     ≈ 1.27 × 10⁻¹⁷.

This is only about 0.037 astronomical units at today's scale. It bounds direct communication from a point during this interval. The 99% cutoff is a diagnostic, not a sharp end to baryogenesis. The bound cannot rule out common initial conditions, residual correlations, chance alignment or later evolution. It does show that local communication alone cannot coordinate the whole visible region by that time.

## 4 · One alternative to test

Raising T_c to 20 million GeV keeps both minima present throughout the reference thermal history. The equilibrium magnitude never falls below 0.671. In the Step 36 tracking approximation the integrated source is 99.90% of its cold value. At g = 0.40 this produces about 137% of the target. Matching the amount would require fitting g ≈ 0.342 if everything else were unchanged. A higher critical temperature avoids this particular thermal restoration mechanism, but it does not select a preferred sign or rule out excitation by other processes.

The next physical test is to evolve a spatial field with fluctuations and measure how often opposite-sign regions form. The stochastic forcing and relaxation coefficient need a microscopic interaction model. Even a perfectly preserved sign cannot explain why the matter-favoring branch was initially chosen.

## Reproduction and sources

Run from this folder with Python 3, NumPy, SciPy and Matplotlib. Keep the adjacent Step 33 and Step 36 folders in place.

```sh
python memory.py
python check.py
python plot.py
```

The [first solution](memory.py) uses time and log amplitude. The [cross-check](check.py) uses log scale factor and the inverse squared amplitude, whose equation is linear. It also neglects the tiny curvature term during reheating. See [results](results.txt), [checks](checks.txt) and [65 trial rates](memory.csv). Numerical agreement checks the implementation of the assumptions.

- [Planck 2018 VI](https://arxiv.org/abs/1807.06209) supplies the reference matter density and Hubble rate.
- [Giudice, Kolb and Riotto](https://arxiv.org/abs/hep-ph/0005123) discuss how the maximum temperature during reheating can exceed the conventional reheat scale.
- [Boyanovsky, de Vega and Holman](https://arxiv.org/abs/hep-ph/9903534) discuss out-of-equilibrium phase ordering and defects. The response law and benchmark choices above are illustrative.

The earlier files are from the [Steps 33–36 archive](https://github.com/mayachee/cosmic-origins/blob/f4e0906c047e9cca8017a16f3e0e8fa30bfa6809/cosmic-origins-33-36.zip). The Step 37 results were generated separately.
