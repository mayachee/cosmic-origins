# Cosmic Origins 30 · Does a bounce explain the arrow of time?

**Gravity can produce a minimum size. That fact alone does not establish a minimum in clustering, an increase in photon entropy, or the formation of memories.** A second result gives a test for an early bounce. In a closed universe governed by ordinary general relativity, the turnaround limits the matter and thermal radiation that can be present. The limits become more restrictive for smaller radii.

![Size, clustering and entropy tests](gravity-and-time.png)

Open **bounce-lab.html** offline. Select **1/10,000**, then **1/million**. The bounds tighten even though the laws and present densities stay the same. The third section implements a separate possible background. Its fluid interpretation fails a stability test.

This is a set of conditional derivations and numerical checks. The general identities and the radiation solution have a history in the literature. No claim of a new fundamental law, physical discovery, or direct observation of a bounce is intended.

## 1 · Three bodies give a counterexample

Use Newtonian gravity in the center-of-mass frame, positive masses, and a collision-free time interval. Define I as the mass-weighted squared radius, V as the negative gravitational potential, T as kinetic energy, E = T + V and D = I′/2. The inverse-distance potential is homogeneous of degree −1, so Euler's identity gives

    I = Σ mᵢ |rᵢ|²,    D = Σ mᵢ rᵢ·vᵢ
    D′ = 2T + V = 2E − V
    I″ = 4E − 2V.

For E ≥ 0, D increases strictly. Any zero of D is the unique minimum of I on that interval. For a complete collision-free solution with time ranging over the real line a zero must occur. Otherwise I is strictly monotone, hence bounded above on one infinite half-line. On that half-line every separation is bounded above, so −V has a strictly positive lower bound. Integrating D′ there contradicts the assumed fixed sign. This is a result about a Newtonian system, not a proof that space itself bounces.

**A separate shape test.** In units G = 1 take three unit masses at

    r₁ = (−b,−h/3),   r₂ = (b,−h/3),   r₃ = (0,2h/3).

Then I = 2b² + 2h²/3 and W = −V = 1/(2b) + 2/√(b²+h²). Choose b = 1, h = 2, b′ = 2c and h′ = −3c with c² = (1/2 + 2/√5)/7 and c positive. Total linear and angular momentum vanish. Also T = 7c² = W and D = 0. Thus E = 0 and I″ = 2W > 0 at this instant.

The shape measure C = √I W is independent of a uniform change of scale. It grows large for a close pair relative to the overall size. Differentiating gives

    W′ = c [−1 + 8/(5√5)] < 0
    C′ = √I W′ ≈ −0.274265 at the size minimum.

Size starts growing while C is still falling. This refutes exact coincidence of the two minima. It is compatible with statistical long-term trends in gravitational clustering. C is a geometric quantity, not a thermodynamic entropy. Only a short regular portion of this three-body trajectory is required for the counterexample.

## 2 · A relativistic bounce with no photon entropy arrow

Now change theories. Take a homogeneous isotropic closed universe with curvature index +1, speed of light one, positive constant Λ and adiabatic thermal radiation. Put λ = Λ/3, B = (8πG/3)ρᵣa⁴ and q = √(1−4λB), where 0 < q < 1. The Friedmann equation and its large-radius solution are

    ȧ² = λa² − 1 + B/a²
    a²(t) = [1 + q cosh(2√λ t)] / (2λ).

Indeed y = λa² and u = √λ t obey (dy/du)² = 4y²−4y+1−q². The proposed solution satisfies this identity and d²y/du² = 4y−2. It reaches a finite minimum at zero and grows in both time directions. This exact classical solution appears in Appendix C of the source listed below.

Thermal photons with fixed degrees of freedom have ργ ∝ T⁴ and sγ ∝ T³. The continuity equation yields aT constant for this adiabatic gas. Therefore the entropy in a fixed comoving region satisfies

    Sγ ∝ a³ T³ = constant.

This gives an explicit bounce with no increase in this entropy. The calculation says nothing about horizon entropy, gravitational entropy or the entropy of other sectors.

**A quantum control.** Let a classical branch label select a unitary U₊ or U₋ acting on a d-state probe. If the probe initially has density matrix I/d, independent of the label, either evolution gives U I U†/d = I/d. Every measurement of that probe alone scores at chance for equally likely labels. More generally, for a common initial probe ρ the distinguishability obeys

    P(success) = 1/2 + ‖U₊ρU₊† − U₋ρU₋†‖₁ / 4
               ≤ 1/2 + ‖ρ − I/d‖₁ / 2.

This follows by the triangle inequality and unitary invariance of the trace norm. It tests a closed, branch-controlled probe only. A probe exchanging entropy with other systems, like the hydrogen in Step 28, can behave differently. Distinguishing the sign of the instantaneous expansion from an earlier event is also a different task from keeping a historical record.

## 3 · A bound that does not require choosing the bounce mechanism

Let x = a/a₀ and K = −Ωₖ₀ = 1/(a₀² H₀²) > 0 for closed geometry. Normalize densities and pressures by today's critical density ρc₀ = 3H₀²/(8πG). Require a regular bounce with H = 0 and Ḣ > 0. The equations in general relativity read

    H²/H₀² = ρ/ρc₀ − K/x²
    Ḣ/H₀² = K/x² − (3/2)(ρ+p)/ρc₀.

At the minimum, ρ/ρc₀ = K/x_b². Further suppose that ordinary nonrelativistic matter is pressureless there, photons are thermal, and the remaining components together obey ρ_other + p_other ≥ 0. The latter is a null energy condition for the other components. A cosmological constant contributes zero to this sum.

Define two dimensionless ratios at the minimum for the same comoving volume.

    fₘ = ρₘ(b) x_b³ / ρₘ(today)
    fₛ = Sγ(b) / Sγ(today).

No conservation of matter or radiation between the two times is assumed. For a thermal photon gas with fixed two polarizations, ργ(b)/ρc₀ = Ωγ fₛ^(4/3)/x_b⁴. Inserting both terms into Ḣ > 0 gives the joint requirement

    (3/2) Ωₘ fₘ / x_b + 2 Ωγ fₛ^(4/3) / x_b² < K.        (1)

Both terms are nonnegative. Dropping either one gives

    fₘ < 2K x_b / (3Ωₘ)
    fₛ < [K x_b²/(2Ωγ)]^(3/4).

These are separate necessary bounds. Satisfying them alone is insufficient for a bounce. A degenerate minimum with Ḣ = 0 requires a non-strict version of (1) and a higher-derivative test. Spatially flat or open geometry cannot give Ḣ > 0 under these energy assumptions.

**Numerical example.** Use Ωₘ = 0.315 and Ωγ = 5.45 × 10⁻⁵, approximately the photon density from Ωγh² ≈ 2.47 × 10⁻⁵ with h ≈ 0.674. Choose K = 0.001 for illustration. Planck 2018 with lensing and BAO reported Ωₖ = 0.0007 ± 0.0019 in a curvature extension. A closed example at Ωₖ = −0.001 is a choice. These model-dependent benchmarks are not a fit to the proposed dynamics.

| Radius fraction x_b | Upper limit on comoving matter | Upper limit on photon entropy |
| ---: | ---: | ---: |
| 0.01 | 2.1164 × 10⁻⁵ | 5.2715 × 10⁻³ |
| 0.0001 | 2.1164 × 10⁻⁷ | 5.2715 × 10⁻⁶ |
| 0.000001 | 2.1164 × 10⁻⁹ | 5.2715 × 10⁻⁹ |

The entries are rounded ratios, not percentages. Reducing the proposed radius by 100 tightens the photon entropy cap by 1,000. If today's matter were conserved as dust back to the minimum, fₘ = 1 would require K > 3Ωₘ/(2x_b) ≥ 0.4725 for x_b ≤ 1. That fails by a wide margin for the chosen small K. Even ignoring matter, conserving today's thermal photon entropy would require x_b > √(2Ωγ/K) ≈ 0.33015 at this K.

These inequalities constrain proposed histories. They do not imply that a bounce actually happened. At very high temperatures a dust description may fail and energy may pass between different species. Equation (1) refers only to components having the stated properties at the two endpoints. Changes to Einstein gravity, a negative contribution to ρ+p, nonthermal photons or strong inhomogeneity require redoing the test. A small photon entropy does not establish a small total entropy.

## 4 · Try to evade the constraint by forming matter and radiation later

To check that the bound leaves a mathematical way forward, prescribe a smooth background. Let Ω₃ = 0.315, Ω₄ = 0.000092 for total radiation, including photons, and r a transition scale in units of a₀. The following dimensionless densities are chosen functions of x, inspired by decaying-vacuum models. The bookkeeping of particles is assumed.

    Cₙ = Ωₙ(1+rⁿ)²,   Uₙ = Cₙ/(xⁿ+rⁿ),   n = 3,4
    V₀ = 1+K−Σ Ωₙ(1+rⁿ)
    F = V₀ + U₃ + U₄ = ρ/ρc₀
    H²/H₀² = F − K/x².

Split Uₙ into material density mₙ = Cₙ xⁿ/(xⁿ+rⁿ)² and a vacuum component Cₙ rⁿ/(xⁿ+rⁿ)². With normalized pressure pₙ = −Uₙ + n mₙ/3, the continuity equation x Uₙ′ = −3(Uₙ+pₙ) holds identically. At x = 1 the two material densities are exactly Ω₃, Ω₄ and H²/H₀² = 1. This is normalization by construction.

**Proof that there is one regular minimum.** Take 0 < K ≤ 0.01 and 0 < r ≤ 10⁻⁴. Write B(x) = x² F(x). For 0 < x ≤ r,

    d(x²Uₙ)/d ln x = x²Uₙ [2 − n xⁿ/(xⁿ+rⁿ)] ≥ 0.

The constant vacuum term makes B strictly increasing. Its limit at zero is zero. For r ≤ x ≤ 1 the matter-like term alone gives B ≥ Ω₃/(2x) ≥ 0.1575 > K. For x ≥ 1, B ≥ V₀ x² > K. Thus B crosses K exactly once below r. Since (dx/d(H₀t))² = B−K, that simple root has positive acceleration. The local solution has x = x_b + B′(x_b)(H₀t)²/4 + higher even powers. No singular sign choice is needed at the minimum.

With fixed photon share in the radiation component and thermal equilibrium assumed, the ratios are

    fₘ(x) = [x³(1+r³)/(x³+r³)]²
    fₛ(x) = [x⁴(1+r⁴)/(x⁴+r⁴)]^(3/2).

For K = 0.001 and r = 10⁻⁶, x_b ≈ 3.2913 × 10⁻¹² and ln(r/x_b) ≈ 12.624. Both ratios near the minimum are approximately 1.27 × 10⁻³³. Those tiny numbers arise from the imposed profiles. The calculation has placed the low photon entropy in the ansatz. It has not explained why nature would choose it. These profiles give increasing comoving photon entropy with increasing radius on both branches. Following a single time coordinate through contraction gives decreasing photon entropy on that half. A microscopic description must address that boundary condition and entropy exchange.

## 5 · Try to break the candidate

If each complete sector Uₙ is treated as one adiabatic barotropic fluid, its squared propagation speed is

    cₙ² = dpₙ/dUₙ = −1 + (n/3)[1 − 2rⁿ/(xⁿ+rⁿ)].

At small x/r this approaches −2 for n = 3 and −7/3 for n = 4. Negative c² makes short-wavelength perturbations grow in this ideal fluid description. **Reject this simple fluid implementation as a stable solution.** A vacuum-plus-particle description with independent perturbations requires explicit transfer equations. The derivative above need not be its physical sound speed.

A distinct reconstruction shows why the radius history cannot decide the microphysics. In reduced Planck units with time τ = H₀t and dimensionless canonical field ϕ = φ/M_Pl, put W = m₃ + 4m₄/3. Along this background set

    dϕ/dτ = √(3 W),    V(ϕ(τ))/ρc₀ = F − W/2.

The kinetic term gives ρ+p = W in critical-density units, and the potential restores the same total density. W is strictly positive at finite x on the bouncing branch, so ϕ is monotonic and can label events even when the same radius occurs twice. The continuity equation implies the homogeneous Klein–Gordon equation. This is a classical internal clock in an already time-parametrized theory. A canonical scalar has a positive kinetic term and unit local propagation speed, but this reconstruction alone supplies no real matter, photon bath or thermal records. It does not verify the full perturbation spectrum, quantum stability or entropy production.

The decisive next test would specify the particle interactions that generate the bath and then evolve their perturbations through H = 0 in regular variables. The equations above establish a constraint and a background example, not a verified complete cosmology.

## 6 · Reproduction

Use Python 3 with NumPy, SciPy, SymPy, mpmath and Matplotlib. Node.js is optional for the lab check.

    python bounce.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- The exact sign and conservation identities are checked symbolically. The direct three-body integration covers −0.35 to +0.35 in model units. Its maximum absolute energy residual is below 1.7 × 10⁻¹². The graphic displays a central subinterval.
- An independent 70-digit bisection checked 486 background roots, with maximum relative discrepancy below 6.6 × 10⁻¹⁵. Every scanned model passes the background bounds and fails the simple early barotropic sound-speed test.
- The offline lab's JavaScript was compared with 1,806 bound pairs, 486 roots and 99 radiation settings in a simulated document. The PNG was inspected visually. Live browser layout was not verified.

## Sources and context

- [Barbour, Koslowski and Mercati, Identification of a Gravitational Arrow of Time](https://arxiv.org/abs/1409.0917) for the Newtonian identity, shape and two-branch picture.
- [Parker and Simon, Appendix C](https://arxiv.org/pdf/gr-qc/9211002#page=43) for the closed radiation and positive vacuum solution.
- [Molina-París and Visser, minimal bounce conditions](https://arxiv.org/abs/gr-qc/9810023) for energy-condition tests of a relativistic bounce.
- [Planck 2018, VI, especially Eq. 47b](https://arxiv.org/abs/1807.06209) and [photon normalization, Eq. 9a](https://arxiv.org/pdf/1312.3558#page=7) for parameter benchmarks.
- [Decaying vacuum with curvature](https://arxiv.org/abs/1502.01913) and [thermodynamics of running vacuum](https://arxiv.org/abs/1509.00163) for related background and entropy models.
- [Scalar field sound speed](https://arxiv.org/abs/1309.4282) for the distinction between barotropic and canonical scalar propagation.

The explicit initial data, budget calculation, chosen interpolation and tests here are for this project. No claim of priority is made.
