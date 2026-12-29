# Cosmic Origins 08 · Can three large directions emerge from nine equal ones?

**Three large and six small can occur without choosing their identities first. The mechanism does not reliably favor this outcome.** In one tested range of initial momenta, three is the minimum positive number of large directions permitting a particular compact force balance. Four also works. The mathematics below specifies the qualifications.

Open **escape-lab.html** offline to compare histories. The numerical results and threshold calculation are exercises in a simplified model, with no claim of novelty or observational confirmation.

![Size test](nine-directions.png)

## What counted as success?

All nine radii start at 1. At each of 129 samples in an observation window, the same three radii must be at least 5 and each of the other six must be between 0.5 and 2. These are chosen size thresholds. A radius must stay in its category. A history can pass with finite radii or fail because one radius temporarily crosses a boundary. No finite window establishes permanent stability.

Each of 15 settings used 2,000 random histories, reusing the seeds across settings. The first window spans s = 7 to 9. At interaction strength γ = 0.4 we continued to s = 14 and s = 24. Here s = ln(1 + H₀t), a dimensionless clock that scales time with the initial expansion rate of each direction. The preselected size of a large direction is a measurement convention. Neither the equations nor the reaction process checks the count three.

| Initial momentum k | First window 7–9 | Window 12–14 | Window 22–24 | All nine large at 22–24 |
|---|---:|---:|---:|---:|
| 0.10 | 360 | 333 | 323 | 1,076 |
| 0.25 | 124 | 70 | 56 | 1,584 |
| 0.50 | 0 | 0 | 0 | 1,830 |

Every late 3+6 case in this table passed the first window with the same large directions. We did not demand continuous membership between the windows. At k = 0.10 and γ = 0.4 the later percentage is 16.15%, with approximate binomial sampling uncertainty of 0.82 percentage points (one standard error). This uncertainty excludes modeling error. The highest early count on the sampled grid was 360. A grid maximum is not a global optimum.

At k = 0.25 and γ = 0.4, 440 histories in the first window had exactly three radii at least 5. Only 124 passed the complementary six-radius test. At k = 0.10, changing γ from 0.4 to 1.6 reduced the early count from 360 to 5. With γ = 0 all radii followed the same trajectory, as required by permutation symmetry and uniqueness of the smooth evolution. Random local reactions break symmetry in individual histories, while the probability law treats each label equally. This is a stochastic mechanism, not a deterministic instability of exactly symmetric data.

**Two illustrations.** At k = 0.10 and γ = 0.4 both selected histories pass the first test. For seed 100002 six radii are about 1.013 at s = 24 and three exceed 15 million. For seed 100005 the six smaller radii rise from 1.59 at s = 9 to 8.57 at s = 24. They look tiny relative to the other three but fail the absolute size criterion. These examples were chosen to illustrate the distinction.

## Physical ingredients and assumptions

The gravitational equations follow [Patil and Brandenberger, Eq. 5](https://arxiv.org/pdf/hep-th/0502069). Their work motivates the use of states that become massless at the self-dual radius. Their construction assumes a split. We choose an effective spectrum with no preferred subset, an averaged momentum distribution, binary occupations and a pressureless energy reservoir. This is not their microscopic string gas. In particular we do not enforce a full string spectrum, quantum number selection rules, or microscopic collision amplitudes. The numerical results are ours.

Use a homogeneous flat nine-torus in Einstein units with fixed ordinary dilaton, 8πG₁₀ = 1, xᵢ = ln Rᵢ, Hᵢ = ẋᵢ, θ = ΣHᵢ and V = ∏Rᵢ. Let wᵢ be 1 if a trapping state is present and 0 otherwise. Every carrier has the same symmetric momentum norm p, as for equal squared components along all axes with sign averaging. Only the additional mass term depends on occupation. In dimensionless units,

    uᵢ = k²/(9 Rᵢ²),     p² = Σuᵢ
    eᵢ² = p² + wᵢ(Rᵢ − 1/Rᵢ)²
    E = Q + Σeᵢ
    Pᵢ = −∂E/∂xᵢ = uᵢ Σⱼ(1/eⱼ) − wᵢ(Rᵢ² − Rᵢ⁻²)/eᵢ.

The pressure derivative holds at fixed occupations and Q. The mass contribution vanishes at Rᵢ = 1, while momentum can still give positive total energy. With all wᵢ = 1, Q = 0 and all Rᵢ = 1 initially, E₀ = 9k. Choose equal outward H₀ = √k/2 to satisfy the constraint. Varying k changes initial energy, pressure response and expansion rate together.

    (θ² − ΣHᵢ²)/2 = E/V
    d(VHᵢ)/dt = Fᵢ = Pᵢ + (E − ΣPⱼ)/8.

Per axis, propose switching wᵢ at rate γ/V per proper time. Creation costs Δ = √(p² + (Rᵢ − 1/Rᵢ)²) − p. Removal has cost −Δ. For signed cost D accept only if Q ≥ D, with probability exp(−max(D,0)/T) and T = 0.05. Accepted jumps set Q ← Q − D, conserving E and leaving the radii and expansion rates continuous. T is a chosen energy scale. The one-way control takes T = 0 and suppresses positive-cost creation. Q has zero pressure. This constant proposal differs from the R²-weighted rates used earlier. We have not fitted this rate to observations. The numerical criterion depends on the chosen time normalization and proposal law.

## A mathematical condition for a compact sector

Consider a candidate late state with d growing unoccupied directions, n = 9 − d occupied directions of common finite radius b, and fixed Q ≥ 0. We test the limiting compact force F_B = 0 as the large radii tend to infinity. This is a force balance condition for static compact radii. We do not infer convergence of the full system from this test.

Write c = k√n/3, x = b² − 1, p = c/b, e = √(c² + x²)/b. The large directional pressures vanish. For each compact direction,

    E = Q + d p + n e
    P_B = (p²/n)(d/p + n/e) − (b² − b⁻²)/e
    8 F_B = E + (d − 1) P_B
          = Q + [8dc/n + (8c² + 2(n−4)x² − 2(d−1)x)/√(c²+x²)]/b.

For d = 1 the first expression gives 8 F_B = E > 0. For d = 2, 3, 4 there is no zero with x ≤ 0. For positive x put z = x/c. Since Q ≥ 0, a necessary condition is

    k ≤ k_max(d)
      = (3/√n) max over z>0 of
        2(d−1)z / [8 + 2(n−4)z² + (8d/n)√(1+z²)].

The derivative changes sign when 8 − 2(n−4)z² + (8d/n)/√(1+z²) = 0. The left side decreases strictly for these d, giving a unique maximum. At Q = 0 the ceiling is sharp for existence of a balance in this ansatz. A positive Q can lower the range. For d = 3, y = √(1+z²) solves y³ − 3y − 1 = 0 with y > 1, giving y = 2 cos(π/9).

| Large d | Compact n | Maximum k for this balance at Q = 0 |
|---:|---:|---:|
| 1 | 8 | No positive k |
| 2 | 7 | 0.134770 |
| 3 | 6 | 0.303968 |
| 4 | 5 | 0.534625 |

Thus when 0.134770… < k < 0.30396754… and Q = 0, three is the smallest positive d allowing this balance. For example, k = 0.25 gives roots near b = 1.078615 for d = 3 and b = 1.044102 for d = 4. Both have negative force slope in the common-radius direction. Full stability against all perturbations and selection probabilities are separate questions. Actual reactions generally produce Q > 0. The comparison is a mathematical limit and does not require that the simulations reach Q = 0 with a split.

The threshold concerns the stated spectrum with the assumed occupations, vanishing large-axis pressures and static compact group. It excludes neither other spectra nor time-dependent compact configurations. There is no claim that k is a measured constant of nature.

## Verification and reproduction

Use a Linux environment with GNU C++17 and OpenMP, Python 3, NumPy, SciPy and Matplotlib. Node.js is optional for the offline interface test. Run in this folder.

    python run.py
    python report.py > diagnostics.txt
    python thresholds.py > balance-checks.txt
    python plot.py
    node check.js

- gas.cpp integrates xᵢ, hᵢ = (dt/ds)Hᵢ and the accumulated proposal rate using fourth-order Runge–Kutta, 64 steps per clock unit. At a unit exponential threshold it bisects the step, selects a uniform axis, applies the acceptance test and restarts the proposal clock. The bit mask identity stores the large subset, with direction 1 as the low bit. Candidate CSV order depends on thread scheduling. Compare rows by seed id. The generator is GNU mt19937_64 seeded from 100001 through 102000. Other standard library distributions may produce different draws.
- scan.csv gives all 15 settings. Column free3 counts unoccupied axes at the endpoint, large3 uses the whole window, and pass36 requires both size categories. Columns split0 through split9 require all remaining radii to be small. Missing totals indicate histories with intermediate radii or category changes. Raw histories are under runs/.
- controls.csv repeats the intermediate and later windows and checks a one-way law. At γ = 0.4, half steps on the first 500 seeds at each k gave the same 3+6 classification and identities as the baseline. The maximum sampled relative constraint residual in the 15-setting scan was below 0.00004. Tightening the compact interval to [1/1.5, 1.5] or loosening to [1/2.5, 2.5] changed the first-window count from 360 to 333 or 384 at k = 0.10, γ = 0.4.
- thresholds.py checks the compact force formula against its unsimplified expression at 800 parameter points. The d = 3 threshold is also checked against the trigonometric solution. No threshold was used to set the simulated number of large directions.
- The next test would vary the momentum distribution and rate law while keeping all axes statistically equivalent. A minimum d that survives those changes would be stronger evidence than the present model-specific threshold.
