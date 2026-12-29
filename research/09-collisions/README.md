# Cosmic Origins 09 · Does collision geometry select exactly three large directions?

**No, for the dynamics tested here.** Even if all string states remain occupied, the symmetric expanding solution grows in all nine directions. At the representative setting, its probability is at least 8.3376% from the subset with no reaction proposals. This counterexample rules out an absolute three-direction ceiling for the tested rules. It leaves open whether three could be statistically favored in other regimes.

Open **collision-lab.html** offline for the 22 settings and three sample histories. All quantities are in dimensionless model units. The research question concerns a possible mechanism in a toy model. Our numerical frequencies are not observational odds.

![Geometry comparison](collision-test.png)

## 1 · What the comparison shows

Each setting starts all nine radii at 1 with one occupied state per direction. Every row uses the same 2,000 seeds, initial momentum k = 0.25, reaction strength γ = 0.4 and fixed ordinary dilaton. The same large radii must stay at or above 5 at all 129 samples from clock s = 22 through 24. In the 3+6 and 4+5 columns all other radii must stay in [0.5,2]. Other includes any configuration outside these three categories. The test does not infer infinite-time stability from finite data.

| Rule | 3+6 | 4+5 | All nine large | Other |
|---|---:|---:|---:|---:|
| Baseline | 56 | 215 | 1,584 | 145 |
| Random orientations | 116 | 57 | 1,795 | 32 |
| Aligned orientations | 107 | 75 | 1,777 | 41 |
| Hard cutoff | 74 | 203 | 1,623 | 100 |

Moving from baseline to random orientations raised the 3+6 share by 3.00 percentage points, with a paired sampling standard error of 0.45 points. The all-nine share also rose from 79.2% to 89.75%. Among all 22 tested settings the highest observed 3+6 frequency was 336/2,000 at γ = 1 with random orientations. That same setting produced 382 cases of 4+5 and 906 cases with all nine large. This finite scan does not optimize over every parameter.

**Why the cutoff fails.** Among 293 hard-cutoff histories reaching four unoccupied axes at γ = 0.4, 232 did so with every radius still below 2 at that instant. Multiple reactions can precede appreciable expansion. In seed 100014 the fourth release occurred at s ≈ 0.322 when the largest radius was about 1.537. That run later passed the 4+5 size test. Seed 100003 took the second route, keeping every state occupied and reaching nine radii near 678.48. Seed 100004 illustrates a 3+6 outcome.

## 2 · Which inputs come from physics?

[Patil and Brandenberger, equation 5](https://arxiv.org/pdf/hep-th/0502069) give the homogeneous Einstein equations and discuss states whose masses vanish at a special radius. [Greene, Kabat and Marnerides](https://arxiv.org/pdf/0908.0955) treat impact parameters for dilute wound strings, with [an anisotropic discussion](https://arxiv.org/pdf/1212.2115). A pair of two-dimensional string worldsheets in spacetime has expected transverse intersection dimension 4 − (d + 1) = 3 − d. Negative values indicate that generic idealized surfaces miss. That counting argument does not forbid unusually aligned encounters, account for finite thickness or ensure that the radii stop growing.

The nine-axis effective spectrum, binary occupations, reservoir, stochastic rates and orientation choices below are assumptions of this experiment. The collision laws are sensitivity tests, including at early times when the dilute, long-string approximation may fail. We do not derive the full quantum string scattering amplitude. In particular adding attenuation to an existing dilution law can overstate suppression. The conclusions concern these models.

## 3 · Combined equations

Let xᵢ = ln Rᵢ, Hᵢ = dxᵢ/dt, θ = ΣHᵢ and V = ∏Rᵢ. Each wᵢ is 1 for an occupied state or 0 for a released direction. The homogeneous torus is spatially flat. Use the Einstein frame with 8πG₁₀ = 1. In our Step 8 spectrum,

    uᵢ = k²/(9Rᵢ²),    p² = Σuᵢ,    eᵢ² = p² + wᵢ(Rᵢ − 1/Rᵢ)²
    E = Q + Σeᵢ,       Pᵢ = uᵢ Σⱼ(1/eⱼ) − wᵢ(Rᵢ² − Rᵢ⁻²)/eᵢ
    (θ² − ΣHᵢ²)/2 = E/V
    d(V Hᵢ)/dt = Pᵢ + (E − ΣPⱼ)/8.

Every axis starts at Rᵢ = 1, Hᵢ = H₀ = √k/2 and wᵢ = 1. The pressureless reservoir Q starts at zero. The displayed clock is s = ln(1 + H₀t). A reaction proposal arrives at rate γ/V per axis in proper time. Re-occupation costs D = √[p² + (Rᵢ − 1/Rᵢ)²] − p. Removal has the opposite signed cost. If Q ≥ D, accept with probability Gᵢ exp[−max(D,0)/0.05]. On acceptance Q becomes Q − D, conserving E at the jump. Gᵢ depends on the radii but is the same for both directions of a flip.

**Rules for Gᵢ.** Keep axis i for winding, allow two other directions for the swept motion, and use the remaining six for transverse offsets. These are simplified axis-aligned collision planes. The generic worldsheet intuition motivates two swept directions in addition to the winding axis. No equation checks for exactly three releases.

- Baseline uses Gᵢ = 1.
- Random orientations choose the two swept axes uniformly out of the other eight at each proposal. For each transverse j set u = max(Rⱼ−1,0)/σ and multiply Gᵢ by ∫₀¹ exp(−u²b²) db = √π erf(u)/(2u), with value 1 at u = 0. This averages independent fresh uniform impact fractions b. The width σ = 0.3, with controls 0.1 and 1. The extra attenuation vanishes at the starting radius.
- Aligned orientations use the two largest other radii for the swept axes. The remaining six use the same factors with σ = 0.3.
- The hard cutoff rejects both directions of a reaction when at least three *other* radii are each at least 2 at that instant. This deliberately stringent stress test has a prescribed dimensional trigger. It cannot independently derive a preferred number of dimensions.

## 4 · An exact counterexample that bypasses collision geometry

Condition on no proposed reaction. By permutation symmetry all Rᵢ remain equal to R, all states stay occupied, Q = 0, and each energy is

    e(R) = √[k² + (R²−1)²] / R.

Since 36 H² = 9e/R⁹, the expanding branch obeys

    H = √e/(2R^(9/2)),     dR/dt = [k² + (R²−1)²]^(1/4)/(2R⁴).

For k > 0 this derivative is strictly positive at every finite R ≥ 1. There is no finite limiting radius because on any bounded interval the derivative has a positive minimum. For large R, dR/dt ∼ 1/(2R³), so R ∼ (2t)^(1/4) as t tends to infinity. The inward pressure of a string along a direction does not cancel the full gravitational source from the gas.

The probability of this trajectory is positive. Before the first proposal the path is deterministic. The integrated intensity of all nine proposal processes is

    Λ = ∫₀^∞ 9γ dt/R⁹
      = 18γ ∫₁^∞ R⁻⁵ [k²+(R²−1)²]^(−1/4) dR
      = 18γ ∫₀¹ u⁴ [k²u⁴+(1−u²)²]^(−1/4) du.

Both integrals are finite for k > 0. At k = 0.25, Λ ≈ 6.21096975858 γ. Thus

    P(all nine grow without bound) ≥ P(no proposal ever) = exp(−Λ) > 0

for every finite nonnegative γ in this class. At γ = 0.4 this lower bound is about 8.34%. In the matched sample, 164/2,000 had no proposals through s = 24. This finite-window count is distinct from the analytical infinite-time probability. Rejected proposals can increase the probability of an unchanged state. The bound also holds for any geometry that merely thins these proposals. The expansion path itself applies if interventions affecting only reactions are turned off completely.

**Small anisotropies.** On the no-reaction path take a traceless first-order perturbation δᵢ of ln Rᵢ. At large radius Pᵢ is asymptotically −Rᵢ. The common trace term cancels for differences. Using R⁴ ∼ 2t gives the leading equation

    δ̈ + 9δ̇/(4t) + δ/(4t²) ≈ 0.

The two leading power laws are t^(−1/4) and t^(−1). This linear calculation suggests decay. It is not a global stability theorem. In a separate nonlinear test we kept all occupations fixed and used initial velocities Hᵢ/H₀ = √(1 + Σvⱼ²/72) + vᵢ, with vᵢ evenly spaced from −ε to ε. These satisfy the gravitational constraint. For ε = 0.001, 0.01 and 0.05 the late slope of ln(max xᵢ − min xᵢ) against s was close to −0.25. See shear.csv and verification.txt.

## 5 · Why the earlier lower bound cannot be combined with an upper bound

The Step 8 lower bound is conditional on a fixed late split with d large unoccupied radii, n = 9 − d equal finite occupied radii b and fixed Q. Let c = k√n/3 and x = b² − 1. In the limit of infinite large radii, the compact source is

    8 F_B = Q + [8dc/n + (8c² + 2(n−4)x² − 2(d−1)x)/√(c²+x²)]/√(1+x).

For d = 1 the source is strictly positive. For d = 2 the maximum k compatible with a zero at Q = 0 is about 0.13477, below our k. A positive Q increases the force. At k = 0.25 both d = 3 and d = 4 admit zeros when Q is sufficiently small. Minimizing the term after Q gives ceilings Q ≈ 0.52393 and Q ≈ 2.45098 respectively. This is a static balance test, not a guarantee of dynamical selection. In the random-orientation run at γ = 0.4, 236 histories ended with three unoccupied axes and 231 of those were below the three-axis Q ceiling. Only 116 passed the 3+6 size test.

The all-nine path has **no compact sector** and never enters that balance calculation. Restricting reactions does not enforce a cap on the number of growing radii. An additional physical mechanism would need to prevent collective expansion when many trapping states persist. One next test would derive the pressure from an explicit allowed string spectrum and its momentum distribution, then check the symmetric solution before introducing another stochastic collision law.

## 6 · Reproduction

Use Python 3 with NumPy, SciPy and Matplotlib, GNU C++17 with OpenMP, and optionally Node.js. Run in this directory.

    python run.py
    python analyze.py
    python verify.py > verification.txt
    python visual.py
    node check.js

- gas.cpp uses fourth-order Runge–Kutta at 64 steps per unit s and locates proposal thresholds by 23 bisections. The geometry generator is separate from the event generator. Runs use GNU mt19937_64 with event seeds 100001–102000 and geometry seeds offset by 2590321. Compare by id as parallel ordering can differ. The main grid contains 4 rules × 5 strengths plus 2 width controls, each with 2,000 rows. Reusing seeds makes these paired comparisons, not 44,000 independent histories.
- outcomes.csv includes all results, paired differences and upper cutoffs for the radius test. The field hit4 counts the first time four axes have no trapping state. The fields four_Rmax and four_Rthird in runs/ refer to the largest and third-largest radii at that instant. The names ending in before_any_double and before_three_double describe the radii at the event only, not the maximum at any earlier moment. No assumption of monotonicity is required.
- At γ = 0.4, repeating the first 500 seeds for each main rule at 128 steps per unit produced zero changes of the 3+6, 4+5 or all-nine classifications (step-check.csv). The baseline reproduces the Step 8 extended run at k = 0.25. Independent quadrature of proper time gave R ≈ 678.483284 at s = 24 with no reactions. The full time integration matched within 10⁻⁵ relative tolerance.
- verify.py creates the three illustrative hard-cutoff traces and the independent shear tests. The web page displays every fourth recorded point of these examples. All numerical results concern this particular model.
