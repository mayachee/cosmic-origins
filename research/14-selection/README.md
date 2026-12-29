# Cosmic Origins 14 · Does stability select three large dimensions?

**No, for the two stability tests performed here.** The original three-dimensional example tolerates a range of changes to its starting radii. A second example with **five** growing directions passes the same tests. The equations explain a preference within a restricted comparison, but that preference disappears when we widen the comparison. This is a numerical counterexample within a simplified model. No probability for the observed universe has been calculated.

![Counts of runs preserving each outcome](selection.png)

Open **selection-lab.html** offline. Change the size of a disturbance and compare the rows. Select “Nine become seven” to see a run in which one extra sphere settles. The dots count spatial directions. They do not represent the geometry of a sphere.

## 1 · What changed since Step 13?

We previously found examples with three, five, seven and nine growing directions. The examples with multiple growing spheres had exactly equal initial radii and fluxes among those spheres. This matters because identical spheres can stay identical even if the slightest difference tends to grow.

We kept the starting rates zero and changed how the initial size is shared among the four spheres. We asked two questions.

1. Does a small relative size difference grow while the geometry is close to the reference solution?
2. When the quantum source and geometry evolve together, do the same directions still grow at late times?

A growing difference need not ruin expansion. The geometry can move away from the starting solution before the difference gets large. Conversely, a damped oscillation carries kinetic energy that can prevent expansion.

## 2 · Geometry and source

Space has a circle of radius A and four round two-spheres of radii Rᵢ. Growing the circle and one sphere gives 1 + 2 = 3 large directions. Growing two spheres with the circle gives five. This construction already groups the spatial directions and singles out the circle.

Use dimensionless gravitational units and set

    xᵢ = Rᵢ⁻²,   bᵢ = ln Rᵢ,   hᵢ = dbᵢ/dt,   H = d ln A/dt,
    P = Σhᵢ,   Θ = H + 2P,   aᵢ = (nᵢ/3)²,   W = Σaᵢxᵢ²,   λ = 0.775.

The four integers nᵢ specify magnetic flux through the spheres. The homogeneous Einstein equations and constraint are

    L = (λ−W)/4 + (ρ−p)/8,
    Ḣ = L−ΘH,    ḣᵢ = L + 2aᵢxᵢ² − xᵢ − Θhᵢ,
    (Θ²−H²−2Σhᵢ²)/2 + Σxᵢ − W = λ + ρ.

Our reference geometry has A = cosh(κt)/κ and static spheres. With K = κ² and zero extra source,

    xᵢ = [1 ± √(1−8aᵢK)]/(4aᵢ),    4K + W = λ.

The plus root gives a smaller sphere at fixed flux and K. The minus root gives a larger one. Source-free equilibrium roots must be real. We used the following branches.

| Fluxes | Roots | K | Growing directions after the pulse without added shape disturbance |
|---|---|---:|---:|
| 2,4,6,8 | +++− | 0.00913713 | 3 |
| 2,4,5,5 | ++−− | 0.03242835 | 5 |
| 2,3,3,3 | +−−− | 0.06553895 | 7 |
| 2,2,2,2 | −−−− | 0.17337184 | 9 |
| 2,4,7,7 | ++++ | 0.02273172 | 5 |

The last row is a new test case. All four spheres are initially on the plus branch. This property alone does not determine how many eventually grow.

The field is the spatially constant mode of the same free massive scalar used in Step 13. We evolve a **difference of two stresses** on the changing geometry. For field solutions v = (f,g)ᵀ obeying v̈ + Θv̇ + m²v = 0, set

    Δ = [[cosh(2r)−1, sinh(2r)], [sinh(2r), cosh(2r)−1]],
    ρ = η(v̇ᵀΔv̇ + m²vᵀΔv)/2,
    p = η(v̇ᵀΔv̇ − m²vᵀΔv)/2.

This uses phase +90°, squeezing r = 0.2, m² = 0.009137131379117905 and baseline effective strength η = 0.0001. The equations give ρ̇ = −Θ(ρ+p). The cap slope D in field.py is the logarithmic derivative of the regular Euclidean scalar mode at its equator. Start v = (1/√(2D),0), v̇ = (0,κ√(D/2)). The reference mode uses each geometry's m/κ. The correlation in Δ is imposed, with no mechanism here to prepare it.

## 3 · An analytic result about the starting geometry

Switch off the extra source for this local test. Linearize about the static spheres using a displacement uᵢ = δbᵢ. On the resting slice the constraint gives −2K Σuᵢ = 0. For zero initial velocities the subspace Σuᵢ = 0 remains invariant at first order. Indeed,

    üᵢ + κ tanh(κt) u̇ᵢ = (4K−2xᵢ)uᵢ + Σⱼ aⱼxⱼ²uⱼ.

Summing the right side gives 2K Σuᵢ since 2aᵢxᵢ² = xᵢ−K. Let B be a 4 by 3 matrix with orthonormal columns spanning the zero-sum subspace. In T = κt, the three independent relative changes y = Bᵀu obey

    y″ + tanh(T)y′ = M y,     M = Bᵀ diag(4−2xᵢ/K) B.

For eigenvalue β of M the late characteristic exponents are (−1 ± √(1+4β))/2. A negative β damps the disturbance. A positive β gives a growing solution, which is excited by a nonzero displacement starting at rest. In fact (cosh T F′)′ = β cosh T F makes F increase from F(0) = 1 when β > 0.

**Counting result.** If s spheres occupy strict minus roots, at least s−1 independent relative modes grow for s ≥ 1. The minus roots have xᵢ < 2K, whereas the strict plus roots have xᵢ > 2K. Restrict a zero-sum vector to the s minus entries. The quadratic form is strictly positive throughout that (s−1)-dimensional subspace except at zero. The spectral theorem then requires at least s−1 positive eigenvalues. All strict plus roots give three negative eigenvalues. A double root requires separate treatment.

| Fluxes | Three eigenvalues β | Growing relative modes |
|---|---|---:|
| 2,4,6,8 | −187.315, −40.988, −8.153 | 0 |
| 2,4,5,5 | −48.388, −6.692, +1.383 | 1 |
| 2,3,3,3 | −20.741, +1.633, +1.633 | 2 |
| 2,2,2,2 | +1.530, +1.530, +1.530 | 3 |
| 2,4,7,7 | −71.632, −12.206, −0.442 | 0 |

**Why this cannot select three.** The proof counts properties of the starting configuration. It puts no restriction of the same form on the final number of large dimensions. An overall change in the sphere product lies outside this relative-size test. In the last row the pulse drives two spheres to grow together, despite damping all three relative modes in the reference problem.

## 4 · Finite disturbances and full homogeneous evolution

Start by correcting the initial x values for the field energy. Share the correction to x−ax² equally among the identical minus spheres, or among the last two equal plus spheres for (2,4,7,7). Then add εv to the log radii, with Σvᵢ = 0 and |v| = 1. Here v denotes a direction in radius space, separate from the two field solutions. Restore the exact resting constraint by multiplying every resulting x by the same factor u near 1. With X and W calculated just before that rescaling,

    u = 2(λ+ρ) / [X + √(X² − 4W(λ+ρ))],     X = Σxᵢ.

Thus ε measures a combined change in log radii, not a percentage applied to every sphere. We use 26 directions formed by normalizing all nonzero triples with entries −1, 0, 1, then mapping them through B. They are a structured test grid. No statistical distribution over geometries is assumed.

The primary grid counts are in selection.png. For ε = 0.0001, both (2,4,6,8) and (2,4,7,7) retained their original outcomes 26 times out of 26. At ε = 0.001 the first retained three in 0 of 26 runs and the second retained five in 2 of 26. The other runs in the figure reached rapid contraction. At the smaller ε = 0.000001, the nine-dimensional case grew in all directions 19 times and in seven directions 7 times. In each of those seven cases the second integrator independently verified the seven-direction fixed point, allowing for relabeling of the spheres.

**Classification.** Integrate to t = 550 or stop when Θ falls to −2. That cutoff indicates rapid contraction. It does not prove a singularity. For a proposed set of finite spheres solve 4L + Σfinite aᵢxᵢ² = λ on the plus roots with K replaced by L. Set all growing x to zero, finite h to zero, and all growing rates to √(L/d), including H. Require maximum absolute error below 10⁻⁶ across all four x and five rates. The counterexample has final H ≈ 0.08731856, h₁,h₂ near zero, and h₃,h₄ near H.

**Sensitivity to normalization.** For the first four rows a separate 416-run scan changed both the grid and the strength. It used 52 normalized Gaussian directions per size, seed 1427, and scaled η in proportion to the product of the reference x values to account for the four sphere areas. The 3, 5, 7 and 9 outcomes survived 52, 7, 0 and 0 times respectively at ε = 0.0001. The new five-direction case retained five in 26 of 26 original grid directions with this rescaling too. Because the second scan changes two inputs it is a sensitivity check only. We have not derived a common microscopic normalization on every perturbed geometry.

## 5 · Predicting the boundary of the three-direction example

The exact evolution satisfies

    d(P/A)/dt = −[Σhᵢ² + (ρ+p)/2]/A.

The field can make the second term negative. Relative oscillations increase the first term. Approximate this competition near the reference solution by keeping first order in η and second order in ε. In the three-direction example the normalized field integral from Step 13 is S ≈ −0.04375850, where S = ∫₀^∞ [(ρ+p)/(ηK)] sech(T) dT on the reference solution.

For each eigenmode solve F″ + tanh(T)F′ = βF, F(0) = 1 and F′(0) = 0. Define Wⱼ = ∫₀^∞ Fⱼ′² sech(T) dT. For the three damped modes the values are 93.46990, 20.30576 and 3.88256. If cⱼ is the component of the unit disturbance along eigenvector j, the leading competition in the integral is proportional to

    η S/2 + ε² Σⱼ Wⱼ cⱼ².

Setting this to zero gives an estimate

    εcrit ≈ √[−η S / (2 Σⱼ Wⱼ cⱼ²)].

At η = 0.0001 the three principal directions give about 0.000153, 0.000328 and 0.000751. A 100-fold decrease in source strength predicts a tenfold decrease in tolerated displacement. We tested both signs of all three eigenvectors at η = 0.0001 and 0.000001, plus the 26 original directions at η = 0.0001. At 95% of each prediction all 38 runs reached three growing directions. At 105% all 38 reached the contraction cutoff.

The formula estimates which way motion starts after the early transient. It neglects changes in geometry, higher orders and later nonlinear growth. The exact integral on a successful expanding trajectory must balance to zero at infinity if P/A tends to zero. This estimate is neither an exact late-time integral nor a proof of a unique threshold. It need not apply to growing relative modes.

## 6 · Verification and scope

The scripts use Python 3, NumPy, SciPy, mpmath and Matplotlib. Run from this folder in order. Use Node.js for the optional lab check.

    python sweep.py
    python estimate.py
    python validate.py
    python counterexample.py
    python display.py
    node check.js

The scripts use up to five processes. The supplied files record the computations.

- sweep.csv contains 520 simulations for the four previous geometries. spectrum.csv contains their three relative modes each. alternative.csv contains 416 sensitivity runs.
- boundary.csv contains 76 tests of the threshold estimate. reruns.csv checks 47 grid outcomes with RK45 instead of DOP853. All matched. The largest absolute change in stopping time was below 2.1 × 10⁻⁸ in model units.
- counterexample.csv contains 164 runs including a baseline, two strengths, three perturbation sizes and seven RK45 checks. Those seven also agreed. The largest sampled constraint error across all five simulation tables was below 6.6 × 10⁻¹⁰. The integrated P/A identity held to within 8 × 10⁻¹⁵ at solver steps.
- The lab shows the primary grid and the new case at the same effective strength. Code key 1 identifies the all-plus reference geometry in the counterexample script. Its measured outcome is recorded separately. The script tests a five-direction endpoint directly.

This analysis is restricted to homogeneous geometry and a prescribed change of one field mode. It does not include the response of the reference vacuum, a derivation of the initial correlations, all spatially varying perturbations, or a probability measure over fluxes. The numerical counterexample specifically challenges selection by relative-size damping and the finite disturbance tests. It does not rule out dimension selection by a more complete theory.

### Background literature

- [Asensio and Seguí, Consequences of Moduli Stabilization in the Einstein-Maxwell Landscape](https://arxiv.org/abs/1207.4908) studies products of two-spheres with a 1+1 dimensional effective spacetime.
- [Brown and Dahlen, Stability and Spectrum of Compactifications on Product Manifolds](https://arxiv.org/abs/1310.6360) considers a broader spectrum of perturbations.
- [Brown, Dahlen and Masoumi, Flux Compactifications on (S₂)ᴺ](https://arxiv.org/abs/1401.7321) describes related flux-supported geometries.

The disturbance grid, conditional argument and numerical conclusions above are calculations for this project. They have not been independently peer reviewed.
