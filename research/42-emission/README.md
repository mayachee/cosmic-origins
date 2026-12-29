# Cosmic Origins 42 · Can the field that biases decays avoid heating itself?

**The original 39.6 GeV field fails in the interaction tested here, even if it keeps its full preference for matter.** Its most optimistic two-body source produces about 1.2 billionths of the target at fixed parent yield. The interaction can also emit a real particle of the field. This competes with the ordinary decays. A different field scale can fit the source, with major costs for the earlier inflation model.

![Maximum two-body source and the timing of the breakdown of linear evolution](decay-test.png)

## 1 · One interaction to test

Step 41 flagged the danger of extrapolating a field-dependent coupling up to the parent mass. Here we test a different model. Put the field dependence on the lighter parent N₁, leaving the loop particle N₂ with a real coupling. This lets us calculate emission in a real decay at the same order as the new interaction. This choice is illustrative. It does not exclude the original N₂-only ansatz or every way to generate a common asymmetry.

Use two-component fermions. Let O = LH + Xφ symbolize the two light channels with equal multiplicities in a toy model. L and X are visible and dark fermions. H and φ are their scalar partners. Add a heavy singlet fermion pair F, Fᶜ with a Dirac mass M_F. One possible set of terms, with its Hermitian conjugate and real couplings, is

    −ℒ ⊃ M_F F Fᶜ + i b S N₁ F + d Fᶜ O + a N₁ O + g N₂ O
          + M₁ N₁²/2 + M₂ N₂²/2.

Take S odd under charge conjugation combined with parity (CP). At tree level, eliminating F and Fᶜ gives a term proportional to i S N₁ O with coefficient of magnitude |C| = |b d|/M_F. Absorb the sign in b or the choice of vacuum. In a uniform background of magnitude f, take

    y₁ = λ₁ = a + i C f,       y₂ = λ₂ = g.

Here λᵢ denotes a dark Yukawa coupling. The scalar self-coupling below is λ without a subscript. Reversing the sign of the background reverses the bias. The model gives no preferred sign. Each parent chooses a decay channel. The same population seeds both net charges.

Numerical choices in GeV are M₁ = 10¹², M₂ = 10¹³, M_F = 10¹⁴, d = 1 and g = 0.40. Use leading terms in M₁/M₂ and M₁/M_F. The effective interaction is used at the decay scale. Higher operators, loop matching, gauge multiplicities and a full Standard Model embedding are outside this calculation.

## 2 · What an extra emitted particle costs

Write S as the background plus a fluctuation. The same coefficient C that produces the imaginary coupling lets N₁ decay to either light pair plus one S quantum. Neglect final masses and consider an unpolarized parent at rest. Let x = 2E_fermion/M₁ and y = 2E_S/M₁. The spin sum is proportional to the fermion energy, giving a factor x relative to the two-body kinematics after removing couplings.

Using [PDG Kinematics, §49.4](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf), integrated Φ₂ = 1/(8π) and dΦ₃ = M₁² dx dy/(128π³) for 0 < y < 1 and 1−y < x < 1. The particles are distinct. The common spin and multiplicity factors cancel.

    ∫ dy ∫ dx x = 1/3
    Γ₃ / Γ₂ = C² M₁² / [48π² (a² + C² f²)]
    ⟨E_S/M₁⟩ = 5/16,      ⟨M₁/E_S⟩ = 9/2.

The means use weight x over the triangle. Direct quadrature in verify.py checks all three integrals. The field energy fraction per parent is 5 B₃/16, where B₃ is the fraction of decays with a real S quantum.

## 3 · An analytic upper bound

Keep the Step 33 width Γ = 1.41822 × 10⁻⁶ GeV and initially hold the parent yield Y_N = 7.04399 × 10⁻⁷ fixed. Use the Step 35 toy normalization with both sectors and charge conjugate channels counted. Define

    A² = 8πΓ/M₁,       K = M₁/√(48π²),      D = (K/f)²
    α = a/A,           β = Cf/A,            B₃ = D β²
    α² + (1+D)β² = 1.

The last equality enforces the total width. Rephase both light channels to make their first couplings real. The second couplings then have phase −arg(a+iCf). Use [Falkowski, Ruderman and Volansky, Eqs. 2.3–2.4](https://arxiv.org/pdf/1101.4936#page=8) for the two-body source and multiply by Γ₂/Γ to normalize per parent. With the selected sign,

    ε_L^(2) = ε_D^(2) = −2 ε₀ αβ,       ε₀ = (3/32π)(M₁/M₂)g²
    Y_B = −(28/79) Y_N ε_L^(2),         Y_D = Y_N ε_D^(2)
    R = (28/79) Y_N ε₀ / Y_B,target = 1.370448.

The target is 8.69818 × 10⁻¹¹ net baryons per unit entropy. We assume no washout, no later charge transfer, a uniform sign and a fixed cold background. We count the new three-body channel in the width and energy budget. We do not compute additional CP-odd interference involving external S, scattering or other operators. This is a bound only on the specified two-body contribution.

Since (|α| − √(1+D)|β|)² ≥ 0,

    |Y_B| / Y_B,target = 2 R |αβ| ≤ R / √(1+D).

Equality holds for α² = (1+D)β² = 1/2. At f = 39.6126 GeV the bound is 1.182 × 10⁻⁹ of the target, corresponding to |Y_B| ≤ 1.028 × 10⁻¹⁹. At the maximum, half the decays radiate S and 15.625% of the energy goes to S. The source falls if emission is suppressed further. The first possible crossing at fixed yield is f = K/√(R²−1) ≈ 4.903 × 10¹⁰ GeV.

**Entropy check.** If S free streams and all remaining energy forms one bath with unchanged degrees of freedom, final bath entropy scales as (1−5B₃/16)^(3/4). Divide the source fraction by this factor and optimize again. Writing q = (1+D)β² and κ = (5/16)D/(1+D), the maximum satisfies 1 + (κ/2−2)q + κq²/2 = 0. Independent numerical maximization gives 1.355 × 10⁻⁹ at the old f and a crossing at 4.282 × 10¹⁰ GeV. Treatment of separate visible and dark bath entropy would require additional assumptions.

## 4 · Energy and symmetry restoration are different tests

The emitted S quanta are energetic. A temperature inferred solely from their energy can misrepresent the impact on the background. See [Tkachev on nonequilibrium symmetry restoration](https://arxiv.org/abs/hep-th/9510146). We compare two limiting distributions. Neither calculation predicts the scattering rate.

**Collisionless limit.** For a dilute population of relativistic free particles, the extra field variance is J = ∫ dn_S/E_S after vacuum subtraction. Expanding the cubic force λS³ around the mean gives a mass-squared shift 3λJ in the Gaussian approximation. With scale factor a normalized to one at reheating onset, initial energy density ρᵢ and u = Γt,

    J(u) = (9/2) B₃ ρᵢ / [M₁² a(u)²] ∫₀ᵘ exp(−v) dv / a(v).

The a⁻² accounts for dilution and redshift of inverse energy. The script integrates this together with the pressureless parent and radiation background. The peak J/B₃ is 1.186 × 10⁷ GeV². A direct integration of the physical moment gives the same peak. For λ = 0.01, the peak shift equals the magnitude of the negative vacuum mass squared at B₃ ≈ 4.41 × 10⁻⁵. This is a curvature diagnostic. A transient positive curvature does not prove the background loses its sign. Large shifts invalidate the fixed-background approximation.

**Internally thermalized limit.** If the emitted energy instead instantly formed a relativistic scalar bath with one degree of freedom and zero chemical potential, its temperature relative to the remaining bath would be [108.75 E/(1−E)]^(1/4), with E = 5B₃/16. The old Step 41 temperature ratio 6.02 × 10⁻⁵ would correspond to B₃ ≈ 3.87 × 10⁻¹⁹. This comparison assumes instantaneous energy redistribution and ignores masses. It is not a universal bound on emission. The scalar S is the field that biases decays, distinct from the dark charge carrier X.

## 5 · A fit and its costs

For f = 10¹² GeV choose α = cos t and β = sin t/√(1+D). Set t = arcsin[√(1+D)/R]/2 to fit the reference target. This is a fitted parameter. The resulting a ≈ 5.477 × 10⁻⁹ and C ≈ 2.375 × 10⁻²¹ GeV⁻¹ imply

| Quantity | Value |
|---|---:|
| Three-body branching fraction | 0.03339% |
| Energy fraction carried by S | 0.01043% |
| Baryon yield at fixed reference entropy | 8.698 × 10⁻¹¹ |
| Signed dark charge yield | −2.454 × 10⁻¹⁰ |
| Peak collisionless self-mass shift divided by m² | 1.19 × 10⁻²⁰ |

Holding m = 8H = 3.961 GeV fixed requires λ = m²/f² = 1.57 × 10⁻²³. The self-interaction transition scale 2f is now much higher than the plasma peak. Thus Step 41's extreme cooling requirement no longer applies. Other interactions could still affect the field. A simple loop power-counting scale |b|M_F/(4π) is around 1.9 million GeV, far above m. This flags a need for a protection mechanism or cancellations. It is not a computed renormalized mass.

We reran the Step 40 linear instability test with the smaller quartic. Use H = 0.49516 GeV, N = ln a during inflation and d(N) = 1 − 1.1² exp(−0.5N). For modes with dimensionless initial wavenumber k ≥ 1, evolve the normalized mode U = √(2k_phys,initial³) S_k/H with

    U″ + 3U′ + [k² exp(−2N) − 64 d(N)]U = 0.

Use the same finite-time initial state as Step 40 with ω = √[k²−64d(0)], U(0) = k√(k/ω), U′(0) = (−1−iω)U(0). Integrate |U|²/(4π²) over d ln k up to the growing-band edge exp(N)√(64d) to get V. The marker 3λV/(64d) = 1 estimates where linear evolution ceases to be reliable. It moves from N = 2.056 to 6.205, crossing the reference horizon exit at 2.292. It does not date final settling. The previous counts of single-sign regions cannot be carried over. A full nonlinear simulation and stability test would be needed.

The large-f example leaves the sign, the couplings and the dark relic abundance unexplained. Inferring the dark matter density would additionally require the dark particle mass, stability and evolution of the symmetric component.

## Reproduction

Use Python 3 with NumPy, SciPy and Matplotlib. Run from the extracted directory.

```sh
export OPENBLAS_NUM_THREADS=1
python test_source.py > results.txt
python verify.py > checks.txt
python timing.py > timing.txt
python figure.py
```

The package includes the Step 33 background in reheating.py and the Step 40 mode solver in inflation.py. The two CSV files give the source ceiling and the injected free-streaming moment per unit branching fraction. Tests check phase space, the source normalization, both analytic maxima and independent radiation moment integrations.
