# Cosmic Origins 15 · Can quantum initial conditions select three dimensions?

**A conditional yes for one ranking, and no unique prediction.** At our original model constant λ = 0.775, the eight largest internal volumes all led to three expanding directions **after** we added the same prepared scalar pulse. The smallest led to nine. Changing λ to 0.777 moved a five-direction example into first place by largest volume. Reversing the field phase at λ = 0.775 led to rapid contraction for all 118 geometries.

![Results for eleven values of the model constant](quantum-ranking.png)

Open **quantum-lab.html** in a browser. The upper controls compare the first-ranked geometry for each rule. The lower controls let you inspect every reference geometry at λ = 0.775. The two panels are independent.

## 1 · Separate the starting geometry from its evolution

We assume one circle and four round two-spheres. The circle supplies one spatial direction and each sphere supplies two. Magnetic flux through each sphere is quantized in units chosen for this model. Because only the squares of the integers enter, we count flux magnitudes, identifying permutations of the four spheres. Searching over geometries leaves the topology fixed.

The no-boundary idea motivates studying smooth compact Euclidean geometries and their continuations to ordinary time. A Euclidean cap is a mathematical boundary condition. It does not describe a measured epoch preceding the Big Bang. In the example below the continued cap on its own expands the circle and leaves all spheres fixed. The additional scalar excitation is an independent assumption.

We calculate a classical Euclidean action for the reference geometry, use it to order candidates and separately calculate the response to a pulse. This distinction matters. A weight for an unexcited starting geometry cannot directly be interpreted as the probability of its excited history.

## 2 · The action reduces to a volume

Use the Einstein–Maxwell convention 8πG₁₀ = 1 and Lorentzian action density R/2 − λ − F²/4. In the Euclidean problem hold magnetic flux fixed. Write A for the circle radius, Rᵢ for sphere radii, xᵢ = 1/Rᵢ², aᵢ = (nᵢ/3)², W = Σaᵢxᵢ², K = κ² > 0. Our compact doubled geometry is a two-sphere of curvature K times four two-spheres of curvatures xᵢ. The first hemisphere closes the circle smoothly at one pole. Its matching equator has zero extrinsic curvature.

    K = xᵢ − 2aᵢxᵢ²,      4K + W = λ.
    A_E(τ) = sin(κτ)/κ,     A(t) = cosh(κt)/κ.

The curvature scalar is 2(K + Σxᵢ) and the magnetic density F²/4 is W. Summing the four first equations gives Σxᵢ = 4K + 2W = λ + W. The Euclidean bulk integrand before the overall minus sign is therefore exactly K. Multiplication by the volume produces

    I_full = −(4π)⁵ [K + Σxᵢ − λ − W] / (K ∏xᵢ)
           = −(4π)⁵ V,       V = 1 / ∏xᵢ.
    I_cap = I_full / 2.

V is the product of squared internal radii. The actual spatial volume of the four spheres is (4π)⁴ V. The external curvature cancels explicitly, though it determines the xᵢ.

A formal amplitude exp(−I_cap/ℏ) gives a squared magnitude proportional to exp(+(4π)⁵ V/ℏ) when all other factors are ignored. It ranks the largest V first. We use the opposite sign as a **sensitivity test**. We have not derived a tunneling state for this system or proved that both signs are admissible. We do not calculate a contour, determinants, negative-mode prescription, classicality of branches, relative coefficients of distinct flux sectors or a probability measure. A comparison of individual candidates also differs from summing over every history with a given dimension count. No observed probability follows.

## 3 · How the integer search terminates

For nonzero flux write qᵢ = 9/(4nᵢ²), sᵢ = √(1−2K/qᵢ). Each radius solves xᵢ = qᵢ(1 + σᵢsᵢ), with σᵢ = ±1. A zero flux instead has xᵢ = K. If all four vanish, K = λ/4. For m ≥ 1 nonzero entries ordered by increasing n, K ≤ qₘ/2. Let Q be the sum of qᵢ over plus signs. Define the balance function G(K) = 4K + W. Since aᵢxᵢ² = (xᵢ−K)/2,

    G(K) − Q = K [4 − m/2 − Σᵢ σᵢ/(1+sᵢ)].

This lies between −2K and 6K. For a partial choice of r entries with known plus sum Qᵣ, the remaining qᵢ cannot exceed q_next. A possible completion must obey

    −q_next ≤ λ − Qᵣ ≤ (m−r+3)q_next.

This bounds the next integer from above whenever the gap is nonzero. The implementation uses rational arithmetic, checks that no zero gap was encountered for the 11 values reported and stops on unresolved cases. A user-chosen flux cutoff was unnecessary. Other λ may require separate analysis, particularly at exact equalities.

For each surviving sign choice set t = 2K/qₘ and bᵢ = nᵢ²/nₘ². On [0,1] the function to isolate is

    G − λ = Σqᵢ/2 − λ + (2−m/4)qₘ t + Σqᵢ σᵢ √(1−bᵢt)/2.

scan.py combines equal radicals. It brackets square roots between rationals spaced by 2⁻⁸⁰ using integer square roots. It discards intervals excluding zero, checks endpoint signs when a derivative enclosure gives monotonicity and bisects other intervals. Singular one-sided derivatives at the upper boundary are bounded with infinities. Unresolved signs or the depth limit stop the calculation. The count is restricted to positive-curvature constant-radius products under these assumptions.

At λ = 31/40 this gives **118 distinct products from 80 flux tuples**. Several flux tuples admit distinct roots. Of these products, 83 have all fluxes nonzero, 23 have one zero, eight have two, three have three and one has four. The largest flux in a solution is 15. verify.py independently refines the isolated intervals by high-precision bisection and reevaluates the action before simplification. The maximum relative discrepancy in V was below 4.6 × 10⁻¹⁴. The minimum gap between successive V values exceeded 0.13.

## 4 · What happens when the field is excited?

Use the Step 13 homogeneous truncation. Let hᵢ = d ln Rᵢ/dt, H = d ln A/dt, Θ = H + 2Σhᵢ. With isotropic field energy ρ and pressure p,

    L = (λ − W)/4 + (ρ−p)/8,
    Ḣ = L − ΘH,    ḣᵢ = L + 2aᵢxᵢ² − xᵢ − Θhᵢ,
    (Θ² − H² − 2Σhᵢ²)/2 + Σxᵢ − W = λ + ρ.

Two constant-mode scalar solutions v = (f,g)ᵀ obey v̈ + Θv̇ + m_field² v = 0 with m_field² = 0.009137131379117905. The covariance change Δ has diagonal entries cosh(2r)−1 and off-diagonal entries ±sinh(2r) at phases ±90°, with r = 0.2. Use η = 0.0001 and

    ρ = η(v̇ᵀΔv̇ + m_field² vᵀΔv)/2,
    p = η(v̇ᵀΔv̇ − m_field² vᵀΔv)/2.

Start v = (1/√(2D),0), v̇ = (0,κ√(D/2)). D is the logarithmic slope of the regular Euclidean reference mode at the equator, evaluated by field.py. The reference solution gives Δ = 0. The pulse is a prescribed correlation between fluctuations of the field and its velocity. Reversing this correlation preserves initial energy, pressure and geometry.

All geometric rates begin at zero. We rescale all xᵢ by one common factor close to unity so that the energy constraint holds with the pulse. This treats unequal fluxes uniformly. It changes the correction convention from Step 14. With X = Σxᵢ the factor is 2(λ+ρ)/(X+√(X²−4W(λ+ρ))). The effective source is a conserved difference of two mode stresses on a shared changing geometry. It omits the renormalized response of the reference vacuum, inhomogeneous modes and volume-dependent changes to microscopic normalization.

We integrate to t = 700 or the rapid contraction cutoff Θ = −2. The latter is a numerical stopping criterion. To classify expansion, we require H > 10⁻⁵. Spheres with xᵢ > 10⁻⁵ are provisionally finite. The fixed point residual must be below 10⁻⁶ across the finite sphere equations, their rates, residual growing curvatures, growing rate differences, L − dH², ρ and p. Here d is one plus twice the number of growing spheres.

| Classification at +90° | 3 | 5 | 7 | 9 |
|---|---:|---:|---:|---:|
| All products | 26 | 31 | 40 | 21 |
| All four fluxes nonzero | 24 | 24 | 25 | 10 |

These are counts of solutions. Counting every product equally would select a different most frequent dimension count from the maximum-volume rule. Neither count supplies the physical measure.

RK45 reproduced all 118 DOP853 classifications including the identities of the finite spheres. The largest difference in final H was below 2.6 × 10⁻¹¹. The original runs had maximum sampled constraint error below 5.7 × 10⁻¹⁰. The reversed-phase runs all reached the contraction cutoff. Thus the action ranking does not explain why the universe would expand from such a start.

## 5 · Why a small change in λ matters

| Model λ | Largest V, zero allowed | Largest V, nonzero required | Smallest V, either |
|---|---|---|---|
| 0.775 | (0,2,4,6) → 3 | (1,2,4,6) → 3 | (3,3,4,4) → 9 |
| 0.777 | (0,0,2,4) → 5 | (1,1,2,4) → 5 | (3,3,4,4) → 9 |
| 0.779 | (0,0,0,2) → 7 | (1,1,2,4) → 5 | (3,3,4,4) → 9 |
| 0.780 | (0,0,0,2) → 7 | (1,1,1,2) → 7 | (3,3,4,4) → 9 |

On a smooth fixed-flux branch with nonzero G′, differentiation gives a useful exact sensitivity rule. Differentiate K = xᵢ−2aᵢxᵢ² to obtain xᵢ′ = 1/(1−4aᵢxᵢ), with primes denoting d/dK. Then Kxᵢ′/xᵢ = 1 + 2aᵢxᵢxᵢ′. Summing yields G′, so

    d ln V / dλ = −1/K.

The largest-volume case at λ = 0.775 has K ≈ 0.01011. Its logarithmic volume changes faster with λ than those of several nearby competitors. Solving pairwise equal-volume equations gives these numerical crossings.

| Flux rule | 3 versus 5 families | 5 versus 7 families |
|---|---:|---:|
| Zero allowed | 0.77600565 | 0.77825835 |
| Nonzero required | 0.77612499 | 0.77967124 |

The labels track the outcomes sampled for those branches. These are pairwise equalities for candidate volumes. Only the 11 discrete λ values in sensitivity.csv were searched over all branches. We make no claim of global optimality at every intermediate λ. The parameter is a dimensionless model input, with no calibration to measured dark energy.

## 6 · Reproduce the calculations

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. Within the extracted folder run the commands below in order. The last check requires Node.js. Several scripts run up to five processes.

    python rank.py
    python verify.py
    python history.py
    python repeat.py
    python sensitivity.py
    python crossing.py
    python display.py
    node check.js

catalogue.csv contains the ranked geometries and the rational intervals in the t coordinate. histories.csv adds the outcomes. repeat.csv contains the independent solver and reversed phase checks. sensitivity.csv contains four comparisons at each λ, including repeated winners. crossings.csv records each pairwise calculation. The lab uses the precomputed results. Its 398 display checks use a mock browser document.

## 7 · Research context and the remaining physical question

- [Lehners, Review of the No-Boundary Wave Function](https://arxiv.org/abs/2303.08802) discusses semiclassical weights, perturbations and conditions for classical histories.
- [Asensio and Seguí, Consequences of Moduli Stabilization in the Einstein-Maxwell Landscape](https://arxiv.org/abs/1207.4908) studies compactification on multiple two-spheres with two extended spacetime dimensions.
- [Bousso and Hawking, Pair Creation of Black Holes During Inflation](https://arxiv.org/abs/gr-qc/9606052) discusses related instanton weight comparisons in a different physical setting.

The ranking and simulations here are project calculations. They have not been peer reviewed. The crucial missing derivation is a single state preparation that predicts both the geometry and the field correlations. In particular, a real Gaussian wavefunction at the equator has zero symmetrized field-momentum covariance, whereas the successful pulse requires a nonzero one. For a normalized real wavefunction with vanishing boundary terms this follows directly from the momentum operator being a real derivative times −i. A real regular free cap by itself cannot prepare the chosen +90° pulse.
