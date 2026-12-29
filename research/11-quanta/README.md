# Cosmic Origins 11 · Does flux quantization select three large directions?

**The six small directions can stay stable with unequal quantized fluxes. The integers alone do not specify how many directions grow.** One fixed set of fluxes admits 3, 5, 7 and 9 growing directions. Even the same four initial rates lead to all four outcomes when their assignments to the spheres change.

Open **quanta-lab.html** offline. Select two spheres to swap their rates, or choose one of the 24 assignments. Slide the model clock forward and read the individual radii. All curves are stored numerical solutions.

![Changing only the assignment of rates](flux-swaps.png)

## 1 · A controlled counterexample

The geometry from Step 10 is one flat spatial axis times four round two-spheres. A growing sphere counts as two expanding directions. Each sphere begins at radius 2, with respectively 2, 4, 6 and 8 conserved flux units. Take m = 3 and λ = 31/40. The flat direction starts at expansion rate H₀ ≈ 0.33781707. The four sphere rates are H₀ plus the offsets −1, −0.5, 0 and 1.5 in some order. Permuting the offsets preserves their sum and sum of squares, so every assignment has exactly the same initial total expansion and satisfies the same gravitational constraint.

| Offset on flux 2 | Flux 4 | Flux 6 | Flux 8 | Growing directions | Stabilized sphere radii |
|---:|---:|---:|---:|---:|---|
| −1 | −0.5 | 0 | 1.5 | 3 | 0.9471, 1.9218, 2.9630 |
| −1 | −0.5 | 1.5 | 0 | 5 | 0.9598, 2.0595 |
| −1 | 1.5 | 0 | −0.5 | 7 | 0.9768 |
| 1.5 | −0.5 | 0 | −1 | 9 | None |

The illustrated set of offsets was chosen in an exploratory search because it exhibits all four outcomes. All 24 assignments were then integrated through time 200. One produced three growing directions, seven produced five, ten produced seven, and six produced nine. They are examples of nonuniqueness. These frequencies have no interpretation as a probability distribution for our universe.

## 2 · What the flux quantum fixes

The physical framework follows [Brown and Dahlen](https://arxiv.org/abs/1310.6360) and [Brown, Dahlen and Masoumi, especially section 3.5](https://arxiv.org/pdf/1401.7321). Here we use our own conventions, keep ten spacetime dimensions, and evolve four spheres from finite radii. The analysis is classical Einstein–Maxwell evolution with quantized magnetic flux. It does not derive a quantum state, relative probabilities for different fluxes or flux-changing tunneling rates.

Take the action density √(−g) [R/2 − Λ − F²/4]. In units with ℏ = 1 let e denote the minimum electric charge in this convention. On sphere i, Fᵢ = fᵢ sin θᵢ dθᵢ ∧ dφᵢ. Then

    ∫ Fᵢ = 4πfᵢ = 2π nᵢ/e,     nᵢ integer
    cᵢ = fᵢ²/2 = nᵢ²/(8e²).

Define c_ref = m²/(8e²) for a positive integer m. Measure time and radius in units of √c_ref. Let aᵢ = cᵢ/c_ref = (nᵢ/m)² and λ = c_ref Λ. Equal nᵢ = m reproduces Step 10. Reversing a flux sign does not change these equations. Flux quantization alone leaves the continuous parameter Λ/(8e²) unspecified. We deliberately kept λ = 0.775 to test the previous example. Changing m at fixed λ changes the physical dimensionless ratio Λ/(8e²) = λ/m², so different m rows are different calibrations. The controlled swap test never changes m, λ or nᵢ.

## 3 · Equilibrium and stability for unequal flux

Let xᵢ = 1/Rᵢ², H be the flat expansion rate, hᵢ = d ln Rᵢ/dt, Θ = H + 2Σhᵢ, and L = (λ − Σaᵢ xᵢ²)/4. The equations are

    ẋᵢ = −2hᵢ xᵢ
    Ḣ = L − Θ H
    ḣᵢ = L + 2aᵢ xᵢ² − xᵢ − Θ hᵢ
    (Θ² − H² − 2Σhᵢ²)/2 + Σxᵢ = λ + Σaᵢ xᵢ².

Suppose N spheres settle while the other spheres and flat axis grow at the same positive limiting rate H*. Let d = 9 − 2N. For the growing group x tends to zero on its spheres and L = d H*². For compact indices i we need

    L = xᵢ − 2aᵢ xᵢ²,      λ = F(L) = 4L + Σ aᵢ xᵢ².

For positive compact fluxes set sᵢ = √(1 − 8aᵢL). The potentially stable root is xᵢ = (1 + sᵢ)/(4aᵢ). This follows by linearizing in compact log radii. The restoring matrix is M = diag(2xᵢ(4aᵢxᵢ−1)) − 1 wᵀ, with wᵢ = aᵢxᵢ² and 1 a vector of ones. A diagonal similarity gives the symmetric form

    diag(2xᵢ(4aᵢxᵢ−1)) − √w (√w)ᵀ.

Any lower-root choice gives a nonpositive diagonal even before subtracting the positive semidefinite term. A zero-flux compact sphere has negative diagonal restoring coefficient and cannot supply a stable mode. For N = 1, 2, 3 the expanding sector permits the linearized constraint to be satisfied by adjusting its expansion rate. On the plus branch the rank-one test for a positive definite matrix is

    Σ wᵢ/(2xᵢsᵢ) < 1   ⇔   F′(L) = 4 − ½Σ(1 + 1/sᵢ) > 0.

The friction is d H* > 0. Thus the rising part of the curve gives stable homogeneous compact-radius modes. The residual curvatures of growing spheres decay to linear order. For the (2,4,6) compact triple at m = 3, H* ≈ 0.05805 and the smallest restoring eigenvalue is about 0.06887. This does not check all field perturbations or quantum decay. We count only d = 3, 5, 7 in the partial compactification scan. Nine expanding directions are possible with xᵢ → 0 and H* = √(λ/36).

## 4 · Counting without an arbitrary maximum flux

For N = 1, 2, 3 we have F(0) = Σ1/(4aᵢ), F′(0) = 4 − N and F″(L) < 0 on 0 < L < 1/(8 max aᵢ). Its derivative approaches negative infinity at the right end. Stable solutions therefore exist exactly when F(0) < λ < max F. Equalities are excluded because expansion or a restoring coefficient vanishes.

Sort the compact flux magnitudes in increasing order. Suppose a prefix of the tuple has been chosen, r entries remain, the next magnitude is n and the remaining budget is B = λ − Σ_prefix m²/(4nᵢ²). Any solution needs B > 0. Every remaining magnitude is at least n. By concavity,

    λ < F(0) + (4−N)/(8 max aᵢ)
    n² < m² [2r + 4 − N] / (8B).

This finite bound can be applied recursively. sectors.py uses exact fractions to enumerate candidates. A numerical estimate of the peak supplies an interior test point. Rational square-root brackets bound both F and its tangent there. The tangent bounds the peak from above by concavity, allowing strict decisions without trusting the rounded peak estimate. Every tested candidate was decided; the program raises an exception if it cannot decide. Radii and eigenvalues are numerical.

| m with λ fixed | 7 growing | 5 growing | 3 growing |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 1 |
| 2 | 0 | 0 | 1 |
| 3 | 1 | 1 | 2 |
| 4 | 1 | 1 | 3 |
| 5 | 2 | 4 | 18 |
| 10 | 3 | 12 | 75 |
| 20 | 6 | 43 | 404 |

These are counts of stable **unordered positive compact tuples** in the specified sectors. They omit sign and label degeneracy and the independent fluxes on growing spheres. They are not counts of all universes or a measure of how often each outcome occurs. For m = 3 the compact tuples are (2), (2,4), (2,4,6) and (3,3,3). The first three are all subsets of the same four-flux example. The m = 1 and 2 rows have three as the sole partially compact outcome among the scanned d values, but still permit all nine to expand.

## 5 · Matched random starts and rapid contraction

Reuse the 2,000 Gaussian draws from Step 10, subtract the mean within each row to obtain vᵢ and set hᵢ(0) = H₀ + vᵢ. With Rᵢ(0) = 2 the constraint gives

    H₀² = [λ + Σ(aᵢ/16 − 1/4) + Σvᵢ²]/36.

The same random offsets are used in each row of the comparison. H₀ changes when needed to satisfy the constraint. The permutation comparison in section 1 keeps H₀ fixed as well.

| Flux tuple | m | 3 grow | 5 grow | 7 grow | 9 grow | Rapid contraction |
|---|---:|---:|---:|---:|---:|---:|
| 3,3,3,3 | 3 | 46 | 0 | 0 | 1,954 | 0 |
| 2,4,6,8 | 3 | 5 | 418 | 747 | 830 | 0 |
| 9,10,11,10 | 10 | 37 | 0 | 0 | 1,902 | 61 |

The last test changes two sphere fluxes by one unit in opposite directions from an equal ten-unit reference. All 37 three-direction histories kept fluxes 9,10,11 compact. The number alone gives no universal odds. Each row depends on the assumed initial velocities and topology.

A pilot integration overflowed in contracting histories. The constrained equations give a reason to stop these trajectories before divergence. Write W = Σaᵢ xᵢ² and X = Σxᵢ. From the equations and constraint,

    Θ̇ = 9λ/4 + 7W/4 − 2X − Θ²
       ≤ λ/2 − Θ²/8 − X/4.

At λ = 0.775 and Θ < −2 the right side is bounded above by −0.028125 Θ². Contraction cannot reverse within these equations, and the expansion scalar must diverge in finite time if the model holds. Integration stops at the first sampled crossing, with status −2. A separate solver verified all 61 crossings. This is a limitation of the classical solution, not evidence about a quantum bounce.

## 6 · Reproduction

Use Python 3 with NumPy, SciPy and Matplotlib, plus optional Node.js. From this directory run

    python sectors.py
    python evolve.py
    python verify.py > checks.txt
    python visual.py
    node check.js

- sectors.csv and sector-counts.csv record equilibrium counts. evolve.py uses fourth-order Runge–Kutta for the matched histories. It classifies by matching each inverse squared radius and expansion rate to an allowed fixed point within 0.0001 at time 200. The tighter 0.000001 check gave identical classifications. The start file contains the common random draws, with zero-based row indices.
- counts.csv summarizes the runs. The raw files give class d, earlier and tighter checks, velocity inputs and final states. Rows flagged −2 store the stopped state. The 24 assignments in permutations.csv match the one-based ordering in histories.csv and the lab.
- verify.py independently evolves all 24 assignments in log radii with adaptive DOP853. The maximum final-state difference was below 4 × 10⁻¹². It also checked all contraction events and repeated both unequal-flux batches at half the step size with no classification changes. The interface uses one time unit between displayed frames, with higher sampling in histories.csv.
- The numerical checks test these equations only. Conserved integer fluxes do not explain how the initial fluxes and velocities were prepared. The topology already gives one privileged axis and four paired directions. A further question is whether a physically motivated preparation process correlates the fluxes with the starting rates strongly enough to favor three.
