# Cosmic Origins 10 · Can magnetic flux hold six dimensions at a fixed size?

**Result.** Yes, in a restricted ten-dimensional Einstein–Maxwell model. A fixed point with three expanding directions and six stabilized directions has positive restoring coefficients for homogeneous changes of the compact radii when 0.75 < λ < 0.80. It is the only locally stable, partially compactified expanding solution among the equal-radius branches considered in that interval. **All nine directions can still expand.** At λ = 0.775, that happened in 1,954 of 2,000 reference histories. The model does not explain why our universe has three large spatial dimensions.

Open **flux-lab.html** offline. The first panel follows two histories, the second compares seven simulation settings, and the third calculates equilibrium radii as λ changes.

![Selected histories at the same physical parameters](flux-test.png)

## 1 · What changed from Step 9

The previous flat torus could expand in every direction even when every string state remained occupied. Here we ask whether curvature and magnetic fields introduce a restoring force. This is a separate branch of the project. There is no string gas or collision process in these equations.

We posit a flat spatial line times four round two-spheres. All four begin with the same radius and magnetic flux. Each sphere has two spatial directions, so if three spheres settle and one grows, the growing group contains 1 + 2 = 3 spatial directions. The expanding sphere still has spherical topology, with its curvature tending to zero. The construction already distinguishes one flat direction and groups the others into pairs. It permits only odd numbers of growing directions when whole factors expand or settle. It cannot explain that topology or select three from nine interchangeable axes.

The model is based on product compactifications studied by [Brown and Dahlen](https://arxiv.org/abs/1310.6360) and [Brown, Dahlen and Masoumi](https://arxiv.org/abs/1401.7321). The latter analyze four-dimensional vacua. Here we hold the total spacetime dimension fixed at ten and compare several possible numbers of small two-spheres. Our scan, initial conditions and parameter choices are illustrative. We claim no priority for the compactification mechanism.

## 2 · Equations and units

Take the action density √(−g) [R/2 − Λ − F²/4] in ten-dimensional gravitational units. Let each sphere of physical radius rᵢ carry a conserved magnetic flux Fᵢ = f sin(θᵢ) dθᵢ ∧ dφᵢ. Its magnetic energy density is c/rᵢ⁴ with c = f²/2 > 0. Use √c as the length and time unit. Write Rᵢ = rᵢ/√c, xᵢ = 1/Rᵢ², λ = cΛ, H for the flat-axis expansion rate and hᵢ = d ln Rᵢ/dt. Define

    Θ = H + 2 Σ hᵢ
    L = (λ − Σ xᵢ²)/4.

The trace-reversed Einstein equations for the homogeneous metric are

    dxᵢ/dt = −2 hᵢ xᵢ
    dH/dt  = L − Θ H
    dhᵢ/dt = L + 2 xᵢ² − xᵢ − Θ hᵢ.

The initial data must satisfy

    (Θ² − H² − 2 Σ hᵢ²)/2 + Σ xᵢ = λ + Σ xᵢ².

In the sphere equation the term −xᵢ comes from positive spatial curvature. The flux contribution 2xᵢ² increases faster under contraction. Neither the flux quantum nor the vacuum energy is calibrated by observations. The constant Λ is independent of the illustrative quantum corrections in section 6.

## 3 · Exact equilibrium and stability test

Let N spheres settle at a common finite radius with x = 1/R². The other 4 − N spheres expand until their xᵢ vanish. Then d = 9 − 2N spatial directions expand with common limiting rate H*. At equilibrium,

    L = x − 2x² = d H*²
    λ − 4x + (8−N)x² = 0
    x± = [2 ± √(4−(8−N)λ)] / (8−N).

A positive external expansion rate requires 0 < x < 1/2. Linearize the N compact log radii around the fixed point. For displacement vector δ the equation is

    δ̈ + d H* δ̇ + M δ = 0
    M = (8x² − 2x) I − x² J,

where J has every entry equal to one. The common displacement has restoring coefficient x[(8−N)x − 2]. Each of the N − 1 independent differences has coefficient x(8x − 2). Both kinds must be positive when present. This selects x+ with 2/(8−N) < x+ < 1/2. The expanding spheres' residual curvatures decay at linear order as exp(−2H*t). Differences of the large-direction expansion rates are damped. This test covers homogeneous radius variations, not all possible inhomogeneous perturbations of matter, flux and geometry.

| Small spheres N | Growing spatial directions d | Open interval for λ |
|---:|---:|---|
| 1 | 7 | 1/4 < λ < 4/7 |
| 2 | 5 | 1/2 < λ < 2/3 |
| 3 | 3 | 3/4 < λ < 4/5 |
| 4 | 1 | Empty |

At the lower endpoint the selected branch has zero external expansion. At the upper endpoint the collective restoring coefficient vanishes. For N = 4 the expanding equal-radius root has a growing collective mode. The separate N = 0 solution has all xᵢ tending to zero and H* = √(λ/36). It exists throughout this scan.

At λ = 0.775 and N = 3 the stable values are x* ≈ 0.47071068, R* ≈ 1.45754837 and H* ≈ 0.09587073. The collective restoring coefficient is 0.16642136 and the two relative coefficients are each 0.83112698. The size is in flux units. No physical size in meters is implied.

**Potential check.** With three compact spheres the four-dimensional Einstein-frame potential along their common radius, up to a positive normalization, is

    V(x) = x³ (λ − 3x + 3x²)
    V′(x) = 3x² (λ − 4x + 5x²).

The upper root has V″(x*) = 3x*²(10x* − 4) > 0. The sign at a stationary point is unchanged under a smooth invertible redefinition to radius or a canonically normalized coordinate. The matrix check above also tests unequal changes in the three radii.

## 4 · A limitation that follows without simulation

For all four initial radii at least 2 and all rates nonnegative, take λ > 0.75. While the radii remain at least 2 we have xᵢ ≤ 1/4 and

    L ≥ (λ − 1/4)/4 > 1/8
    2xᵢ² − xᵢ ≥ −1/8.

So the source for every sphere is at least (λ − 0.75)/4 > 0. The flat source is positive too. At any first zero of a rate its derivative is positive, preventing a crossing to contraction. These inequalities therefore continue to hold. Moreover dΘ/dt ≤ 9λ/4 − Θ² on this region, giving a finite upper bound on Θ. Each rate is driven by a strictly positive lower bound against bounded damping, so eventually it stays above a positive constant. All radii grow without bound.

This result depends on the initial radius threshold and the signs of the starting rates. It does not prove that two initially shrinking spheres are necessary in general. Their appearance in all 46 reference successes is a feature of this sample.

## 5 · Time evolution and initial conditions

Start each sphere at R = 2 with unit flat scale factor. Draw four independent standard Gaussians zᵢ per run and subtract their mean. Use

    vᵢ = σ(zᵢ − mean z)
    H₀ = √[(λ − 0.75 + Σvᵢ²)/36]
    hᵢ(0) = H₀ + vᵢ.

This enforces the constraint and makes the four sphere labels statistically interchangeable. Large σ allows considerable initial contraction. These are arbitrary initial conditions, not a probability measure supplied by cosmology. The same 2,000 draws are reused across settings. At σ = 0 every start is identical.

| λ | σ | Three expand | Nine expand | Unresolved |
|---:|---:|---:|---:|---:|
| 0.775 | 0 | 0 | 2,000 | 0 |
| 0.775 | 0.1 | 0 | 2,000 | 0 |
| 0.775 | 0.5 | 1 | 1,999 | 0 |
| 0.775 | 1 | 46 | 1,954 | 0 |
| 0.755 | 1 | 157 | 1,843 | 0 |
| 0.790 | 1 | 4 | 1,996 | 0 |
| 0.805 | 1 | 0 | 2,000 | 0 |

A row matches the expanding fixed point at time 200 if every xᵢ and rate is within 0.0001 of its target, allowing any permutation of the small spheres. This is a finite-time check. At λ = 0.775, σ = 1 the same 46 pass with tolerance 0.000001. At λ = 0.755 the stricter count falls to 145 and none met the original tolerance by time 100. Convergence slows near the lower boundary. The zero-spread row represents repeated copies of one deterministic trajectory.

Of 835 reference starts with one sphere contracting, none reached three growing directions. Of 1,102 with two contracting, 19 did. Of 63 with three contracting, 27 did. The fastest expanding initial sphere was the sole growing sphere in all 46 successes. The four labels were selected 11, 6, 18 and 11 times. These results motivate studying which initial velocity distributions a physical preparation mechanism would supply.

## 6 · Quantum vacuum energy as a separate sensitivity check

[Greene and Levin](https://arxiv.org/abs/0707.1062) discuss how Casimir energies can affect stabilization. For a massless field with a common length scale in a flat ten-dimensional example, dimensional scaling suggests a density proportional to R⁻¹⁰. The curved product space can introduce additional spectral, curvature and renormalization effects. We have not computed its quantum stress tensor.

To see the sensitivity to a correction of this scaling, add C x⁵ inside the brackets of the potential in section 3. Along the common-radius direction this gives

    V_C = x³(λ − 3x + 3x² + Cx⁵)
    V_C′ = 3x²[λ − 4x + 5x² + (8/3)Cx⁵].

At λ = 0.775, C = −0.1 and +0.1 move the nearby radial minimum to x ≈ 0.47972 and 0.46225 respectively. C = −1 removes the radial minimum in this ansatz. The coefficients were chosen as sensitivity tests. These changes were not included in the dynamical counts. A single nonzero power term alone has no finite stationary radius. A real calculation would require specified fields, boundary conditions and a renormalization prescription.

## 7 · Reproduce and inspect

Use Python 3 with NumPy, SciPy and Matplotlib. Node.js is optional for checking the interactive page. Run in this directory.

    python dynamics.py > run.txt
    python checks.py > checks.txt
    python figure.py
    node check.js

- dynamics.py evolves the full nine variables using fourth-order Runge–Kutta with step sizes 0.0025, 0.025 and 0.1 on successive intervals. The maximum sampled absolute constraint error was below 8 × 10⁻⁹ in the scan. starting-draws.csv and final-states.csv correspond by row, with zero-based draw numbers. The last file covers λ = 0.775, σ = 1.
- checks.py halves every step and repeats those 2,000 starts. No final classification changed. It also solves 12 selected cases with SciPy DOP853 in log radii and checks the compact and expanding variables at time 200. trajectories.csv records two examples, draws 165 and 0. vacuum-sensitivity.csv lists the positive stationary points for five hypothetical corrections.
- scan.csv, initial-rates.csv and checks.txt contain the aggregate and diagnostic results. The illustrated examples were selected for clarity.

**Next question.** Does the three-direction outcome survive when the equal magnetic fluxes are perturbed or quantized independently? Equal flux and the chosen product topology are central assumptions. Comparing neighboring flux sectors is a direct test of robustness before attaching cosmological significance to this branch.
