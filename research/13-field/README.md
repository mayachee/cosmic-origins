# Cosmic Origins 13 · Can a quantum field start expansion?

**Yes, under specific assumptions.** A prepared quantum state of a free scalar field supplies a negative weighted average of energy density plus pressure in the model. When the geometry responds in a simplified simulation, one circle and one two-sphere can expand while three two-spheres settle. That gives three growing spatial directions and six finite ones. A symmetric vacuum cannot provide the same signal on the fixed product geometry.

The calculation leaves two choices unexplained. We put in the quantum correlations by hand, and we chose which sphere radii and magnetic fluxes to start with. Other choices gave five, seven and nine growing directions. The model does not explain why our universe has three large spatial dimensions.

![Three phases and the resulting geometry](quantum-pulse.png)

Open **field-lab.html** in a browser. Pick 0°, then +90°, then −90°. The graph measures a cumulative effect. Its slope can reverse, so the first instant can be misleading. The simulation result below the graph appears only at settings tested in the separate gravity calculation.

## 1 · Why the sign matters

Work in ten spacetime dimensions. Space is a circle of radius A and four round spheres of radii Rᵢ. Define H = d ln A/dt, hᵢ = d ln Rᵢ/dt, P = Σhᵢ and Θ = H + 2P. In the units used here the sum of the time and circle components of Einstein's equations in an orthonormal frame gives

    d(P/A)/dt = −[Σhᵢ² + (ρ + p∥)/2]/A.

Here ρ is energy density and p∥ is the pressure around the circle. The magnetic flux through the spheres and a cosmological constant both give zero for this combination. For a solution starting at rest with P/A returning to zero as A grows and with convergent integrals,

    ∫₀^∞ (ρ + p∥) dt/A = −2 ∫₀^∞ Σhᵢ² dt/A < 0

if any sphere moves. This is an exact necessary condition on the **responding** geometry. The factor dt/A also arises on an affinely parametrized null ray around the circle because its time component is proportional to 1/A.

We first hold the sphere sizes fixed and set A = cosh(κt)/κ, with circle angle of period 2π. Time and the circle form two-dimensional de Sitter spacetime. If the state respects its symmetries, the corresponding block of the covariantly renormalized mean stress tensor must be B times the metric. Local boosts leave no other invariant symmetric two-tensor. Thus ρ = −B and p∥ = B. **The invariant vacuum gives exactly zero** for the needed combination. Its other components can still change the equilibrium. Flat-space Casimir energy is not a substitute for this calculation.

## 2 · Changing one oscillator

Use a free real minimally coupled scalar. Each spherical harmonic has effective mass squared equal to the bare mass squared plus Σ ℓᵢ(ℓᵢ+1)/Rᵢ². Take μ = m_eff/κ > 0, T = κt and circle momentum j = 0,1,2,… . A real pair of functions f,g satisfies

    v″ + tanh(T) v′ + [μ² + j² sech²(T)]v = 0,     v = (f,g)ᵀ.

Primes now mean d/dT. The reference state is specified by regularity on the Euclidean hemisphere. For h = 1/2 + √(1/4 − μ²), put

    F(w) = ₂F₁(h,1−h;1+j;(1−w)/2),
    b(χ) = tan(χ/2)^j F(cos χ),   D = b′(π/2)/b(π/2),
    v(0) = (1/√(2D),0)ᵀ,   v′(0) = (0,√(D/2))ᵀ.

The derivative of b is with respect to χ. D is positive because the regular positive solution obeys (sinχ b′)′ = (μ² sinχ + j²/sinχ)b. This sets the Wronskian to sech(T)/2. The massless zero mode is excluded.

For quadratures Q and Π with [Q,Π] = 2i the reference covariance is the identity. Use a zero-mean squeezed Gaussian with symmetrized covariance

    Γ = cosh(2r) 𝟙 + sinh(2r) [[cos φ, sin φ], [sin φ, −cos φ]].

Its determinant is one. The phase controls the covariance between the field and its velocity. Changing finitely many modes gives a finite difference of stresses on the same geometry. For j > 0 use equal, independent sine and cosine oscillators to maintain homogeneity. Exciting angular harmonics on the spheres would likewise require complete symmetric multiplets. All coupled runs use the spatially constant mode.

After removing a positive normalization, the change in ρ + p∥ and its future integral are

    N(T) = v′ᵀ(Γ−𝟙)v′ + j² sech²(T) vᵀ(Γ−𝟙)v,
    S(T) = ∫₀ᵀ N(s) sech(s) ds.

The mass terms cancel in N. For the constant mode the omitted factor is κ²/[2π ∏ᵢ(4πRᵢ²)] in canonical field units. Other multiplets have their own positive factors. S describes a fixed background. To first order in the source strength, at a fixed time, the change in P/A is proportional to −S. An unstable geometry can leave this linear regime. The late-time value of S alone cannot prove the final geometry.

## 3 · A cancellation for time-symmetric states

Write M = ∫₀^∞ sech(T)[v′v′ᵀ + j² sech²(T) vvᵀ]dT, with diagonal entries I_f, I_g and off-diagonal K. Then S(∞) = tr[M(Γ−𝟙)].

**Claim.** For these regular modes I_f = I_g = I. To see this, set z = sinh T, w = iz. The continued solution is

    u = f − i g = [(1−w)/(1+w)]^(j/2) F(w) / [√(2D) F(0)].
    I_f − I_g − 2iK = ∫₀^∞ [u_z² + j²u²/(1+z²)²] dz.

Rotate the contour clockwise onto z = −is, s ≥ 0. In this quadrant Re w ≥ 0, so the argument of the hypergeometric function has real part at most 1/2. Squaring removes the half-integer branch of the prefactor. At z = −i and j ≥ 1 the two terms of order (z+i)^(j−2) cancel because 1+z² has slope −2i there. The remainder is of order (z+i)^(j−1) or higher. For j = 0 the point is already regular. The mode equation at infinity has powers z^(−h) and z^(h−1), allowing logarithms at a repeated root. Both decay for μ > 0, and the large arc integral vanishes. Along the rotated ray u is real or purely imaginary, and the squared integrand in brackets is real on both sides of s = 1. Since dz = −i ds, the integral has zero real part. This proves the claim.

Consequently

    S(∞) = 2I[cosh(2r)−1] + 2K sinh(2r) sin φ.

Time reversal flips φ. At φ = 0 or π the future integral is nonnegative, even when N starts negative. In fact any single-oscillator state with zero symmetrized field-velocity second moment has nonnegative S, since the two diagonal second moments sum to at least two by uncertainty. Adding past and future for a squeezed state gives 4I[cosh(2r)−1] ≥ 0. A negative future half is consistent with a nonnegative complete integral.

## 4 · How negative can the effect be?

For **any state of this oscillator with finite second moments**, let Y be its symmetrized second-moment matrix, including any displacement. The uncertainty principle gives det Y ≥ 1. M is a positive Gram matrix. Applying the arithmetic-geometric mean inequality to the eigenvalues of M^(1/2) Y M^(1/2) yields

    S(∞) ≥ 2√det M − tr M = 2[√(I²−K²) − I].

For positive definite M, equality is attained by the pure Gaussian Y = √det(M) M⁻¹. This bound concerns one mode on this fixed background. It does not bound the sum over arbitrary field excitations or determine the initial state.

For μ = 1 and j = 0, I ≈ 0.21839094 and K ≈ −0.09637127. The best value is **−0.04482687**, at φ = +90° and r ≈ 0.23691. For the example r = 0.20, the sign is negative precisely when sin φ > (I/|K|) tanh r ≈ 0.4473. This is a condition on the fixed-background integral.

| Phase at r = 0.20 | N(0) | S(∞) | Gravity test at η = 0.0001 |
|---|---:|---:|---|
| 0° | −0.12189 | +0.03541 | Rapid contraction |
| +90° | +0.02998 | −0.04376 | Three growing directions |
| −90° | +0.02998 | +0.11458 | Rapid contraction |

A useful warning comes from the same oscillator. For a centered Gaussian the variance of the integrated quadratic observable is 2 tr(MΓMΓ) − 4 det M by Wick contraction. At +90° and r = 0.20 the standard deviation is about 0.041, comparable with the magnitude of its mean. At the optimum the variance of this particular integrated oscillator observable vanishes. Local stress fluctuations and other modes still require study.

## 5 · Letting the geometry respond

We evolved only the **difference** of two zero-mode stresses on a common changing metric. This defines an exactly conserved effective source. The omitted reference stress on a changing metric need not be zero. These runs are a truncation of the theory, with no calculation of that vacuum polarization, other quantum modes or a self-consistent Euclidean preparation.

Let xᵢ = Rᵢ⁻², aᵢ = (nᵢ/3)², λ = 0.775, W = Σaᵢxᵢ². Dots mean d/dt. The two solutions now obey v̈ + Θ v̇ + m²v = 0. Put Δ = Γ−𝟙 and let η > 0 absorb the normalization and gravitational coupling. Then

    ρ = η(v̇ᵀΔv̇ + m²vᵀΔv)/2,   p = η(v̇ᵀΔv̇ − m²vᵀΔv)/2,
    ρ̇ + Θ(ρ+p) = 0,
    L = (λ − W)/4 + (ρ − p)/8,
    Ḣ = L − ΘH,     ḣᵢ = L + 2aᵢ xᵢ² − xᵢ − Θhᵢ,
    (Θ² − H² − 2Σhᵢ²)/2 + Σxᵢ − W = λ + ρ.

The 1/8 follows from trace reversal in ten dimensions. At the unperturbed equilibrium solve 4κ² + W = λ with xᵢ = [1 ± √(1−8aᵢκ²)]/(4aᵢ). Start the circle at 1/κ and all rates at zero. Correct the low-root x values equally to satisfy the last equation with the field present. This is a choice of initial data. The ±90° runs have identical starting geometry and energy density.

At fluxes (2,4,6,8) and signs +++−, κ ≈ 0.095588. A scan of eight phases at each of three strengths η = 0.01, 0.0001, 0.000001 gave growth at +45°, +90° and +135° at each strength. The other five angles reached Θ = −2, our rapid contraction stopping criterion. This event does not establish a singularity. Growth was classified at t = 550 by testing all rates and inverse squared sphere radii against the target fixed point within 10⁻⁶. For three growing directions the common growing rate approached 0.05805. These are finite-time outcomes, with no probabilities assigned.

Keeping m fixed at the baseline κ, the same dimensionless η = 0.0001, φ = +90° and r = 0.20 gave the following examples. Varying the geometry changes the ratio m/κ. Holding η fixed need not correspond to the same microscopic coupling after volume normalization.

| Flux integers | Root signs | S(∞) | Directions growing |
|---|---|---:|---:|
| 2, 4, 6, 8 | +++− | −0.04376 | 3 |
| 2, 4, 5, 5 | ++−− | −0.02639 | 5 |
| 2, 3, 3, 3 | +−−− | −0.01589 | 7 |
| 2, 2, 2, 2 | −−−− | −0.00685 | 9 |

These examples respect exact symmetry among equal low-root spheres. Their robustness to broken symmetry has not been established. This construction does not assign relative probabilities to the four starts.

## 6 · What is still missing?

The regular free hemisphere used here prepares the reference state. Obtaining the required time-asymmetric correlations dynamically would require a further state preparation mechanism. Optimizing the future integral deliberately selects a time direction. It cannot explain the origin of that direction. A decisive next test would derive the covariance from a specified interacting preparation and retain the renormalized stress on the evolving geometry. An initial slice at rest gives no evidence of a contracting history before it. This calculation establishes neither a stable Big Bounce nor the observed origin of space, time, dark matter or dark energy.

## Reproduce and check

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. From this folder run the following commands. Node.js is needed only for the optional interface check.

    python field.py
    python response.py
    python variants.py
    python bounds.py
    python chart.py
    python lab.py
    node check.js

- **modes.csv** includes 35 choices of mass and circle momentum. The two diagonal integrals agreed to within 2.1 × 10⁻¹³, with the upper limit approximated by T = 36. Independent cap integration reproduced D to within 1.3 × 10⁻¹². A direct continuation check tested 30 values of u. These tests supplement the analytic argument.
- **response.csv**, **response-traces.csv** and **variants.csv** record the gravity tests. The maximum absolute constraint residual across the 24 baseline runs and the four variant runs was below 10⁻¹⁰ at solver steps. **crosscheck.csv** compares two integration methods for three phases. The largest sampled difference in a log radius or rate was below 7 × 10⁻⁸.
- **bounds.py** checks the optimum, the single-oscillator variance and the continued solutions. The check logs give values for this run. **check.js** checks 1,260 combinations in the offline lab with a mock page.

### Background reading

- [Pérez-Nadal, Roura and Verdaguer, Stress tensor fluctuations in de Sitter spacetime](https://arxiv.org/abs/0911.4870) covers scalar fields in the invariant vacuum and stress correlations.
- [NIST DLMF, §14.3](https://dlmf.nist.gov/14.3) and [§14.8](https://dlmf.nist.gov/14.8) supply related Legendre representations and asymptotics.
- [Rosso, Achronal averaged null energy condition for extremal horizons and (A)dS](https://arxiv.org/abs/2005.06476) gives context for complete light-ray averages. Its theorems are distinct from this future-half calculation on a product geometry.

The derivation and numerical examples here are working calculations. No claim of priority or experimental confirmation is made.
