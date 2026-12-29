# Cosmic Origins 07 · Can fixing the dilaton keep six directions small?

**Outcome.** The six radii cannot all stay bounded while three expand without limit in the gas defined below. The argument allows both a fixed dilaton and a homogeneous scalar with nonnegative potential. A different string spectrum passes a local restoring-force test, but so do several other dimension counts.

Open **dilaton-lab.html** offline to vary the field model, elapsed time and dimension count.

![Fixed field test](six-radii.png)

## 1 · A direct experiment

Start all nine circles at unit radius with the same outward expansion rate. Give three directions only momentum and six both momentum and winding. This deliberately grants the desired split first. If the small directions cannot stay small even after this choice, counting winding pairs alone cannot explain compactification. Every direction obeys the same gravitational law.

| Dilaton model | Final model time | Each free radius A | Each wrapped radius B |
|---|---:|---:|---:|
| Held fixed | 10 billion | 15,205.66 | 44.55 |
| Quadratic potential, mass 1 | 300 | 10.720 | 3.596 |
| Quadratic potential, mass 4 | 300 | 11.220 | 3.457 |

The shorter moving-field integrations resolve the scalar oscillations. Compare at the same time when judging the effect of different masses. The long run illustrates unlimited growth, which is established by the argument below. The labels free and wrapped stay fixed in the numerical runs. The proof also covers changes of winding pattern with the stated matter content.

## 2 · What changed since step 6?

The earlier clock was built from the shifted dilaton. Here we evolve proper time in the ten-dimensional Einstein frame with 8πG₁₀ = 1 and no spatial curvature. We treat the ordinary dilaton as externally fixed with zero residual potential, or use a canonical homogeneous scalar χ and U(χ) ≥ 0. A fixed field is an ideal limit. Substituting a constant into the previous unconstrained dilaton equation would generally conflict with the matter source. We have also changed the initial expansion rates to satisfy the Einstein constraint. The previous numerical frequencies cannot be carried over.

For each circle write Hᵢ = d ln Rᵢ/dt and let V = ∏Rᵢ. Use comoving energy E and directional pressure times volume Pᵢ. With θ = ΣHᵢ, the Einstein equations are

    (θ² − ΣHᵢ²)/2 = E/V
    d(V Hᵢ)/dt = Fᵢ = Pᵢ + (E − ΣPⱼ)/8.

These follow from the trace-reversed Einstein equations for a homogeneous diagonal flat metric, as in [Patil and Brandenberger, Eq. 5](https://arxiv.org/pdf/hep-th/0502069). An outward contribution common to all directions competes with the inward tension in each wrapped direction.

We keep the binary gas from step 6, with momentum energies Mᵢ and winding energies Wᵢ in Einstein units.

| State | Mᵢ | Wᵢ |
|---|---:|---:|
| Free | 4/Rᵢ | 0 |
| Wrapped | 2/Rᵢ | 2 f(χ) Rᵢ |

Write M = ΣMᵢ, W = ΣWᵢ. The nonnegative pressureless reservoir Q starts at 4. A flip must conserve E by paying the energy difference from Q, with no impulsive changes in Hᵢ or χ velocity. Require locally finite jumps. Let K = V χ̇²/2 and L = V U(χ). Then

    E = M + W + Q + K + L
    Pᵢ = Mᵢ − Wᵢ + K − L
    Fᵢ = Mᵢ − Wᵢ + W/4 + Q/8 + L/4
    V̈ = ΣFᵢ = M + 5W/4 + 9Q/8 + 9L/4.

The field kinetic term cancels in Fᵢ but contributes to the constraint. For fixed χ = 0 take f = 1, K = L = 0. The moving examples choose f = exp(χ/√2), U = m²χ²/2 and use χ̈ + θχ̇ + m²χ = −W/(√2 V). This source compensates for the energy exchanged through f. Initially χ = χ̇ = 0, E = 40 and all Hᵢ = √(40/36). The scalar model is illustrative. The bound only requires nonnegative winding energies and the stated pressures.

## 3 · A bound on the six smaller radii

Suppose a fixed set S of six directions is no larger than the remaining three throughout an interval. Define Y = Σᵢ∈S ln Rᵢ, and denote sums over S by subscripts. The six have at least half the total momentum energy. Indeed, if r is the largest radius in S, then M_S ≥ 12/r and the rest contribute at most 12/r. Also W_S ≤ W. Summing the six equations gives

    d(V Ẏ)/dt = M_S − W_S + 3W/2 + 3Q/4 + 3L/2
               ≥ M/2 + W/2 + 3Q/4 + 3L/2
               ≥ (2/5) V̈.

This is a pointwise statement. It does not require a particular scattering rate, a statistically favored configuration, or equal radii within a group. S must stay the same set during integration. The check in test_dilaton.py evaluates all 512 winding assignments at 100 choices of other inputs. The algebra proves the inequality for all allowed values.

**Equal start.** With equal positive initial Hᵢ, Ẏ(0) = (6/9)θ(0). Integrating the inequality first for VẎ and then for Y gives Y(t) ≥ (2/5) ln V(t) for initial unit radii and persistent ordering. Write B = exp(Y/6) and A for the geometric mean of the other three. Since V = A³B⁶,

    B ≥ A^(1/3).

For the fixed-field, constant-assignment symmetric run the ordering follows directly. In each wrapped direction F_B = 2/B + B + Q/8 > 0, so B ≥ 1. The difference F_A − F_B = 4/A − 2/B + 2B > 0 ensures A ≥ B. Both groups keep expanding. The moving examples check ordering numerically on the sample grid. The bound requires ordering over the interval.

**Arbitrary earlier evolution.** Suppose three fixed directions eventually grow without limit while six remain bounded above by r*. There is then a late interval with exactly that ordering. The integration constant in VẎ ≥ (2/5)V̇ + C can have either sign. But V̈ ≥ M_S ≥ 12/r*, so V̇ grows without bound. Eventually Ẏ ≥ (1/5)V̇/V. Integration forces Y to diverge, contradicting bounded radii. This excludes a permanently bounded six-radius sector for regular solutions continuing to infinite proper time. It does not imply that every radius must grow at the same rate, or exclude a long transient hierarchy.

## 4 · Does freezing the ordinary dilaton restore late reactions?

For the fixed field only, take the illustrative proper-time creation rate Γᵢ = γ Rᵢ² Aᵢ/V with constant γ ≥ 0. Here Aᵢ is the Metropolis acceptance of step 6 with cost 2(Rᵢ − 1/Rᵢ), scale 0 < T ≤ 2, and rejection when Q is insufficient. This is an extra kinetic assumption. Then Rᵢ² Aᵢ ≤ 1. For Rᵢ > 1 use 2(Rᵢ − 1/Rᵢ) ≥ 4 ln Rᵢ. For smaller radii the result is immediate.

The constraint and ΣHᵢ² ≥ θ²/9 imply θ² ≥ 9E/(4V). Also E ≥ M ≥ 18 V^(−1/9) by the arithmetic–geometric mean inequality. On the expanding branch,

    V̇ ≥ √(81/2) V^(4/9)
    ∫ from t₀ to infinity dt/V ≤ 9 V(t₀)^(−4/9) / [4 √(81/2)].

The total expected number of future creations is bounded by 9γ times this integral. Hence almost surely only finitely many pairs can re-form. There are at most nine more spontaneous releases than creations. Even holding the coupling constant permits freeze-out through volume dilution. This proof does not assume the step 6 clock or numerical rate calibration. The trajectory plots have no stochastic flips.

## 5 · One physical way to change the outcome

[Battefeld and Watson](https://arxiv.org/abs/hep-th/0510022) discuss the limitations of ordinary massive winding modes. [Patil and Brandenberger, Eqs. 45–46](https://arxiv.org/pdf/hep-th/0502069) analyze a different gas with states that become massless at the self-dual radius. The previous pressure decomposition does not apply to that spectrum.

Take their local radius restoring matrix up to a positive common factor. For nine spatial dimensions, d large and n = 9 − d compact, it is 8Iₙ − Jₙ, where J has all entries one. A uniform displacement of the compact radii has eigenvalue 8 − n = d − 1. The n − 1 relative shifts, whose sum vanishes, have eigenvalue 8. For d = 2, 3, 4 the common-mode eigenvalue is 1, 2, 3 respectively. All are positive. This is a comparison of local restoring forces at an assumed split. It supplies no unique selection of three and does not establish global stability or cosmological probabilities.

**Next discriminating test.** Start all nine directions equivalently with enhanced symmetry states and evolve their occupations and backreaction. Compare the frequency of two, three and four escaping directions as the initial energy and interaction strength change. A simulation which preassigns the number of compact radii cannot answer that question.

## Reproducibility and limits

Run in this directory with Python 3, NumPy, SciPy and Matplotlib. The last command optionally uses Node.js.

    python test_dilaton.py > checks.txt
    python visual.py
    node check.js

The two integrators are DOP853 and RK45 in SciPy with relative tolerances 10⁻¹⁰ and 2 × 10⁻¹¹. Both solve the same equations in s = ln(1+t), using scaled velocities (1+t)Hᵢ and (1+t)χ̇. The maximum sampled relative radius disagreement was below 2 × 10⁻¹⁰. The fractional Einstein constraint residual stayed below 2 × 10⁻⁹. These tests check integration, not the assumptions. trajectories.csv has 401 records per model, restoring-modes.csv contains the eigenvalue scan, and checks.txt records the diagnostics.

No negative potentials, fluxes, spatial curvature, higher-derivative corrections, or additional stress sources enter the bound. Lengths, masses and times are dimensionless model quantities. These calculations do not establish that our universe contained nine spatial dimensions or that it followed any of these histories.
