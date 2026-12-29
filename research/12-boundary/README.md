# Cosmic Origins 12 · What can set the initial conditions?

**The Wheeler–DeWitt equation alone does not give the probability of three expanding directions.** We can nevertheless derive a sharp restriction. In this model, if the four spherical factors start at rest and the stress obeys the null energy condition along the remaining direction, the universe cannot reach the desired state with one expanding sphere and three finite, stable spheres. The proof is in section 3.

[Open the offline lab](boundary-lab.html) to compare an exactly balanced start, motion in opposite directions, and an assumed extra energy source. See [the original questions](QUESTIONS.md) for what this leaves unresolved.

![Growth from rest in three models](starting-from-rest.png)

## 1 · Same local dynamics, one explicit topology choice

Step 11 used a flat spatial direction and four round two-spheres in a ten-dimensional Einstein–Maxwell model. Here the flat direction is a circle of radius A and angular period 2π so it can close smoothly in a Euclidean geometry. This global identification is an additional assumption. Each sphere has radius Rᵢ. There are 1 + 4 × 2 = 9 spatial directions. The goal is growth of A and one Rᵢ while the other three radii approach nonzero constants. A sphere does not become topologically flat just because it grows.

Use dimensionless gravitational units from Step 11, flux integers (2,4,6,8), aᵢ = (nᵢ/3)² and λ = 31/40. Define

    H = d ln A/dt,  hᵢ = d ln Rᵢ/dt,  P = Σ hᵢ,  Θ = H + 2P,
    xᵢ = Rᵢ⁻²,  X = Σ xᵢ,  W = Σ aᵢ xᵢ²,  L = (λ − W)/4.

P is a sum of rates, not pressure. The source-free flux equations and constraint are

    Ḣ = L − ΘH
    ḣᵢ = L + 2aᵢ xᵢ² − xᵢ − Θhᵢ
    2HP + 2P² − Σ hᵢ² = U,     U = λ + W − X.

The formulas describe a symmetry-restricted classical theory. No measured cosmic time or particle mass has been substituted. Gravitational units set the coupling in the Einstein equations to one.

## 2 · What the quantum equation says

Let q = (ln A, ln R₁,…,ln R₄), d = (1,2,2,2,2)ᵀ, α = dᵀq, V = exp α and G = diag(d) − ddᵀ. Omitting a common spatial coordinate volume, the reduced action with lapse N is

    S = ∫ dt [V q̇ᵀ G q̇/(2N) − N V U].

Varying N gives the constraint above. The canonical momentum is p = V G q̇/N. Multiplying the classical constraint by V and choosing constant kinetic operator ordering gives one minisuperspace Wheeler–DeWitt equation

    [−ℏ² (G⁻¹)ᴬᴮ ∂ₐ∂ᵦ/2 + exp(2α) U(q)] Ψ(q) = 0,
    G⁻¹ = diag(1/dᵢ) − 11ᵀ/8.

The multiplication before quantization and the ordering are choices. Here 1 is a five-component column of ones. The kinetic form has one negative direction and dᵀG⁻¹d = −9/8. Thus the constant α surfaces are locally valid Cauchy surfaces for this wave equation. This is a statement about the partial differential equation, not a claim that volume always works as a physical clock.

**Why there is no unique probability.** Smooth initial data for Ψ and its normal derivative on a noncharacteristic spacelike slice can be varied. The equation is real, so if Ψ solves it, so does Ψ*. Their currents

    Jᴬ = ℏ Im[Ψ* (G⁻¹)ᴬᴮ ∂ᵦΨ]

have opposite signs and the same |Ψ|². The real potential implies ∂ₐJᴬ = 0. A real standing wave can have zero net current. Therefore the differential equation and |Ψ|² alone cannot specify even a net orientation of the flux. A state prescription and a rule for weighting histories are needed. This argument does not exclude predictions after those extra choices.

**Where time can enter.** In the leading semiclassical approximation Ψ ≈ B exp(iS/ℏ), the phase satisfies (∇S)ᵀG⁻¹∇S/2 + V²U = 0. A selected phase defines a tangent q̇ = (N/V)G⁻¹∇S along its classical histories. This gives an approximate branch-dependent evolution parameter. At a point with p = 0 that tangent vanishes and this construction alone supplies no clock through the turn. The numerical runs below solve classical equations. They do not solve for a normalizable, unique quantum state.

## 3 · Exact restriction on growth from rest

In the original model, summing the four h equations and substituting the constraint gives

    Ṗ = HP − Σ hᵢ²
    d(P/A)/dt = −Σ hᵢ²/A ≤ 0.

There is a useful generalization. With a homogeneous diagonal stress tensor, denote its energy density by ρ and pressure along the circle by p∥, including all sources. The sum of the time-time and circle-circle orthonormal Einstein equations cancels the trace term, yielding

    d(P/A)/dt = −[Σ hᵢ² + (ρ + p∥)/2]/A.

The original magnetic flux and cosmological constant saturate ρ + p∥ = 0. The null energy condition along the circle is ρ + p∥ ≥ 0. Suppose the radii remain positive in the interval considered. If P starts zero or negative, it cannot later be positive. But P = d ln(∏ Rᵢ)/dt. Growth of one sphere without bound with the other three approaching positive constants would make the product diverge. That is impossible under these hypotheses. This does not forbid growth of one factor at the cost of other factors shrinking to zero.

A real, smooth Euclidean solution continued directly across a real matching surface to real Lorentzian evolution must have zero first derivatives there. Under continuation they would otherwise become imaginary. The restriction therefore applies to that specific prescription, even beyond the constant-sphere example. It does not cover general complex saddles, topology changes, inhomogeneous states, modified gravitational equations or sources violating the stated inequality. It is not a no-go theorem for quantum cosmology as a whole.

## 4 · A regular cap and its unstable mode

As a concrete test, close off the circle smoothly while the four spheres retain constant finite radii. For this product geometry

    A_E(τ) = sin(κτ)/κ,   0 ≤ τ ≤ π/(2κ),
    A(t) = cosh(κt)/κ,    Rᵢ(t) = Rᵢ(0).

The first coordinate τ is a Euclidean coordinate. It does not describe a measured time before our Big Bang. Put K = κ². The radius equations require

    xᵢ = [1 + σᵢ√(1 − 8aᵢK)]/(4aᵢ),     σᵢ = ±1,
    F(K) = 4K + Σ aᵢ xᵢ² = λ.

For the chosen fluxes the unique positive product root uses (+,+,+,−) and has K ≈ 0.00913713138. The starting radii are approximately (0.94669, 1.91814, 2.94788, 9.62507). All initial rates vanish. Only the circle expands in the exact solution. This is a real classical saddle candidate. We have not established its contribution to any particular quantum path integral.

**Check of uniqueness within this product form.** For 0 ≤ K ≤ 1/(8a₄), write sᵢ = √(1−8aᵢK). Then F′ = 2 − (Σσᵢ/sᵢ)/2. The all-plus branch decreases to about 0.78943, above λ. The (+,+,+,−) branch increases from 0.765625 to about 0.78943 since 1/s₃ ≤ 1/s₄ and 1/s₁ + 1/s₂ < 4. A minus sign on one of the first three costs at least s₃/(4a₃) relative to all plus. Restoring a plus on the fourth recovers at most s₃/(4a₄). Every remaining branch is thus bounded above by 0.789429 − √(1−a₃/a₄)[1/(4a₃)−1/(4a₄)] < 0.772. No uniqueness beyond this restricted product family follows.

**Why a tiny push matters.** For wᵢ = aᵢxᵢ² the linear compact-radius matrix is M = diag(4wᵢ − 2K) − 1wᵀ. Its eigenvalues are approximately 1.71152, 0.37452, 0.07449 and −0.01827. The last equals −2K and has vector vᵢ proportional to 1/wᵢ. With max vᵢ = 1, the linear perturbation δ ln Rᵢ = εvᵢ sinh(κt) obeys the linearized equations and constraint. It changes sign when the starting rates reverse. The exact balanced trajectory cannot choose a sign by itself.

## 5 · Classical perturbation tests

For a chosen direction vector p set hᵢ(0) = κεpᵢ and H(0) = 0. Leave the first three sphere radii unchanged. Correct x₄ by order ε² to satisfy λ + W − X = 2P² − Σhᵢ² exactly up to roundoff. This correction is identical for p and −p. Perturbing the velocity is additional input and does not come from the exact real cap.

In the single unstable mode, all six positive ε values from 10⁻⁶ to 0.1 reached the three-direction state and all six negatives entered rapid contraction. For a broader test, we used 1,000 normalized independent Gaussian four-vectors and their exact reversals at each magnitude. Each row reuses the same directions. Results count deterministic trajectories.

| Magnitude | Three grow | Rapid contraction | Of the contractions, starts with P > 0 |
|---|---:|---:|---:|
| 0.001 | 1,000 | 1,000 | 0 |
| 0.01 | 995 | 1,005 | 5 |
| 0.1 | 963 | 1,037 | 37 |

Pairing imposed a 50–50 split in the initial sign of P. There is no inferred quantum 50–50 probability. The exceptions show that P > 0 is necessary under the hypotheses, but does not guarantee success. A run passes at time 420 if its four inverse squared radii and five expansion rates lie within 10⁻⁶ of the Step 11 fixed point. The first three radii there are about 0.94711, 1.92184 and 2.96297. The circle and fourth sphere expand at limiting fractional rate 0.05805.

Integration stops if Θ reaches −2. For the original model the constraint gives Θ̇ ≤ λ/2 − Θ²/8 − X/4. At λ = 0.775, once Θ ≤ −2 it decreases at least as fast as the comparison law Θ̇ = −0.028125 Θ². This is a classical focusing condition. It does not settle the fate of the system in quantum gravity.

## 6 · Can any added source permit growth from rest?

The exact identity requires the integral of −(ρ+p∥)/(2A) to overcome the nonnegative integral of Σhᵢ²/A for P to become positive from rest. This identifies a test for a proposed stress tensor. It does not identify a quantum field that passes it.

We tried a smooth, deliberately constructed extra density. Let κ₀ be the unmodified baseline cap κ and set

    ρₑ = C[1 + (κ₀ A)²]^(−m),    D = A dρₑ/dA,
    p∥,ₑ = −ρₑ − D,               p_sphere,ₑ = −ρₑ.

This satisfies the homogeneous energy conservation equation. For m = 5 the large-circle power is A⁻¹⁰, motivated by massless Casimir scaling in flat ten-dimensional examples. The smoothing, sign and magnitude are assumed. A curved quantum stress tensor can behave differently. We have not supplied a microscopic field theory, demonstrated stability of this source's fluctuations, or shown that it is realized in nature.

Here ρₑ + p∥,ₑ = −D. At rest, Ṗ = D/2. For C < 0 this is positive. Each field equation gains a term, ρₑ/4 − 7D/8 for the circle and ρₑ/4 + D/8 for each sphere. The constraint gains ρₑ on the right side. The cap is recalculated for each source; its initial radii differ slightly. We solve the Euclidean continuation with A = 0, A′ = 1 and Rᵢ′ = 0 at the smooth pole and all first derivatives zero at the matching surface. We start a small distance from the pole, with the leading regular series, and adjust the matching time as a boundary-value parameter.

With m = 3, 5, 7 and |C| = 10⁻⁵, 10⁻⁴, 10⁻³, all nine negative amplitudes reached the three-direction solution. All nine positive amplitudes met the contraction threshold. In the positive cases D < 0 and ρₑ is bounded by 0.001, so the previous bound on Θ̇ gains at most 0.0005. The conclusion of rapid contraction is unchanged. The comparison was designed to probe a necessary condition, not estimate how common such matter is.

**Counterexamples with the same density law.** Keeping λ, κ₀, m = 5 and C = −0.0001 fixed, we constructed other regular starts by changing the flux tuple and choosing a product root to continue. The plus and minus signs here name the algebraic roots before adding the source.

| Flux units | Seed root signs | Growing directions at the endpoint |
|---|---|---:|
| 2, 4, 6, 8 | + + + − | 3 |
| 2, 4, 5, 5 | + + − − | 5 |
| 2, 3, 3, 3 | + − − − | 7 |
| 2, 2, 2, 2 | − − − − | 9 |

These are chosen examples, not an enumeration. They make the central limitation explicit. A mechanism that lets expansion begin is insufficient to explain why exactly three directions were selected. There is no derivation of a prior over fluxes or saddles.

## 7 · Verification and reproduction

Use Python 3 with NumPy, SciPy, SymPy and Matplotlib, GNU C++17 with OpenMP, and optionally Node.js. Run the following from the extracted folder. The figures and HTML can be opened without recompiling.

    python cap.py > cap-checks.txt
    python ensemble.py > ensemble-checks.txt
    python smooth.py > smooth-checks.txt
    python alternatives.py
    python check.py > verification.txt
    python visual.py
    node check.js

- cap.py computes the exact product solution and adaptive DOP853 histories in log radii. The unperturbed analytic formula avoids numerical drift off the unstable solution.
- ensemble.cpp evolves inverse squared radii using Runge–Kutta at steps 0.05 and 0.025. Halving the step changed none of the 6,000 classifications. The worst sampled constraint error on the fine mesh was below 1.3 × 10⁻⁷. In ensemble.csv, outcome 3 means a match to the three-direction solution, −1 means the rapid contraction threshold, and 0 would indicate an unresolved history.
- check.py verifies the algebra symbolically, and cross-checks 87 ensemble histories with an adaptive solver, including all 42 contractions starting at P > 0. All categories agree. Stopping times differ by at most one fine step.
- smooth.py uses a collocation boundary-value solver and DOP853. All 18 outcomes agreed after reducing the fractional pole cutoff from 10⁻⁵ to 10⁻⁶, tightening tolerances and switching the real-time solver to RK45. alternatives.py tests the four flux examples above, with κ₀ held fixed in the source.
- The interactive page displays the exact baseline, the 12 unstable-mode tests, and the six m = 5 energy tests. The clock has a different endpoint for each history. The positive-term plot ends at its stopping event. It makes no claim about evolution after that event.

## 8 · Research basis and scope

- [Kiefer and Sandhöfer, Quantum Cosmology](https://arxiv.org/abs/0804.0672) treats the Wheeler–DeWitt equation, semiclassical time and boundary conditions.
- [Halliwell, Hartle and Hertog, What is the No-Boundary Wave Function of the Universe?](https://arxiv.org/abs/1812.01760) discusses the need to specify saddle points and a quantum state. Our real product-cap test is much narrower.
- [Bousso and Hawking, The Probability for Primordial Black Holes](https://arxiv.org/abs/gr-qc/9506047) gives a lower-dimensional example of the sine-to-cosh continuation. The ten-dimensional cap and test runs here use the specific Step 11 ansatz.
- [Brown and Dahlen, Stability and Spectrum of Compactifications on Product Manifolds](https://arxiv.org/abs/1310.6360) and [Brown, Dahlen and Masoumi, Flux Compactifications on (S²)ᴺ](https://arxiv.org/abs/1401.7321) motivate the flux model.
- [Greene and Levin, Dark Energy and Stabilization of Extra Dimensions](https://arxiv.org/abs/0707.1062) discusses the sensitivity of vacuum stress to geometry and field content. It does not provide our chosen source.

No novelty claim is made for the identities or the numerical models. A decisive next physical calculation would specify a quantum state and field spectrum, compute the renormalized stress tensor on this geometry, and check the integrated condition in section 6. Another path would allow complex boundary saddles rather than assume exact rest.
