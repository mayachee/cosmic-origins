# Cosmic Origins 25 · Can gravity generate the correlation a memory needs?

**An inflationary interaction creates a three-field correlation from initially independent Gaussian modes. The excitation counter used in Step 24 cannot see the part linear in this interaction.** Measuring signed field amplitudes can reveal it, but converting those signs into a memory requires extra hardware or interactions. The origins of the vacuum, low entropy and an arrow of time remain open.

![Different memory responses in a two-component illustration](field-readout.png)

Open **bispectrum-lab.html** offline. Reverse the sign of x, then erase the relative phase. The second panel uses an independent calculation with illustrative inflation parameters. The enlarged first-panel example is a test of the detector.

## 1 · What is being calculated?

Step 24 postulated a conversion involving one memory bit, one radiation mode and two tensor modes on a closed radiation background. That generator was a design choice. Here we change the background to spatially flat single-field slow-roll inflation and replace the radiation variable by a scalar curvature perturbation. The tensor modes are perturbations of the metric. This is a test of a possible source of correlations, not a derivation of the Step 24 apparatus.

We use quantum fields on a semiclassical background with a canonical inflaton and Einstein gravity. The Bunch–Davies prescription fixes a special free Gaussian vacuum in the far past, and the interaction is treated perturbatively. Distinct selected modes have a vanishing connected three-point function at zeroth order. The state is pure and highly ordered. An uncorrelated vacuum is very different from the maximally mixed control in Step 24.

## 2 · From the action to a nonzero moment

Use units with reduced Planck mass one. Start with

    S = ∫ d⁴x √(−g) [R/2 − (∂φ)²/2 − V(φ)].
    ε = −Ḣ/H²,     a(η) ≈ −1/(Hη).

In comoving gauge the spatial metric is a² exp(2ζ) exp(γ), with γ transverse and traceless. We use the published reduction by [Maldacena, sections 3.4 and 4.3](https://arxiv.org/pdf/astro-ph/0210603). The lapse and shift are constrained variables. After eliminating these, integrating by parts and redefining the scalar, equation (3.19) gives the following leading term in conformal time:

    S₃ = (εH/2) ∫ dη d³x a³ γ′ᵢⱼ γ′ᵢⱼ ∂⁻² ζ′_c .

Here ζ_c is the redefined scalar. The factor H in front is important. We take the cubic interaction Hamiltonian as minus the cubic Lagrangian in free variables at this order. A prime on a field denotes a conformal-time derivative. The tensor polarization convention is eᵢⱼ eᵢⱼ = 2.

For a wave number s, write the free mode as √P_s (1+i sη) exp(−i sη). At late time

    Pζ(q) = H²/(4εq³),     Pγ(k) = H²/k³ per polarization.

For a closed triangle of wave vectors, let q, k and r denote their lengths, K = q+k+r and E the contraction of the two polarization tensors. Remove the momentum delta function from the connected expectation to obtain B. The leading in-in correction is twice the imaginary part of the expectation of the three late fields followed by the integrated interaction. In this expression:

1. The inverse Laplacian supplies −1/q². The two ways to pair the tensor fields give a factor of two.
2. A late-time mode contracted with the conjugate derivative gives P_s s²η exp(i sη). The q² cancels the inverse Laplacian, and the three powers of η cancel those in a³.
3. Along the vacuum contour the integral of exp(i Kη) from the tilted past to 0 is −i/K.

The result for this **bulk derivative term** is

    B_c(q,k,r) = (2ε/H²) Pζ(q) Pγ(k) Pγ(r) (kr)² E/K .

It is nonzero for generic orientations. As q/k tends to zero, k ≈ r and E approaches 2 for aligned polarizations. Thus B_c/[Pζ(q) Pγ(k)] tends to 2ε, equal to −n_t at leading slow roll, as in the consistency check in equation (4.14).

**Scope.** The formula is for ζ_c. The full finite-triangle correlator of ζ also includes the field redefinition (3.18). We have not calculated the complete observable bispectrum or late-time transfer effects. A long adiabatic mode can act like a rescaling of coordinates. The squeezed-limit check alone does not demonstrate an observable local signal. See [Pajer, Schmidt and Zaldarriaga on observed squeezed correlations](https://arxiv.org/abs/1305.0824).

## 3 · A specified, finite example

Take Fourier vectors (1,0,0), (0,N,0) and (−1,−N,0) in a periodic box of volume V = (2πL)³, with integer L. The third magnitude is r = √(1+N²). Choose plus polarization using a common out-of-plane axis and rotate the third polarization basis by α. Then E = [1+(N/r)²] cos(2α). At 45 degrees the overlap vanishes. This changes the component measured, not the sign of the fundamental interaction.

Use Fourier coefficients defined by the volume integral with exp(−i k·x). For a real field, normalize each real cosine amplitude by X_s = √[2/(V P_s)] Re φ_s. At zeroth order X, Y and Z are independent standard normal variables. Of the eight terms in the product of three real parts, two conserve momentum. The normalized moment is

    κ = ⟨XYZ⟩_c = B_c / √[2V Pζ(q) Pγ(k) Pγ(r)].

At first order in this cubic interaction, the marginal Gaussian density receives a correction φ(X)φ(Y)φ(Z) κXYZ. Single and pair corrections vanish for these distinct modes. This expression is a perturbative rule for computing moments, not a positive density to sample in the far tails. Integrating against the product of the three signs gives

    c_sign = ⟨sgn X sgn Y sgn Z⟩ = (2/π)^(3/2) κ

to leading order, since a unit Gaussian has mean absolute value √(2/π). With a negative sign encoded as one, each sign string has probability [1+c_sign(−1)^(number of ones)]/8 to this order. That is the parity structure used in Step 24, now for **signs**. Field signs are not occupation numbers.

Set ε = 0.001 by choice, L = 1, N = 128 and α = 0. Use A_s = 2.1 × 10⁻⁹ as an illustrative scalar amplitude and H² = 8π² ε A_s. The amplitude is motivated by [Planck 2018, table 2](https://arxiv.org/abs/1807.06209). The other settings are not a fit to data.

| Quantity | Leading result |
| --- | ---: |
| Bulk response B_c / (Pζ Pγ) | 0.001992066 |
| Normalized moment κ | 1.821014 × 10⁻⁸ |
| Three-sign correlation | 9.249825 × 10⁻⁹ |
| Probability of even sign count minus 1/2 | 4.624912 × 10⁻⁹ |
| Ideal sign-based memory zero probability minus 1/2 | 1.156228 × 10⁻⁹ |
| Ideal nine-copy majority success minus 1/2 | 2.845405 × 10⁻⁹ |

These numbers refer to this finite box and choice of modes. At fixed physical wave numbers κ scales as V^(−1/2). They are not a universal prediction, signal-to-noise forecast or measured probability. The nine-copy illustration assumes independent copies, with no derivation of nine independent cosmological triangles. The table gives the linear correction, without implying physical precision at the displayed number of digits.

## 4 · Why the original readout misses the linear effect

Introduce an interaction strength g multiplying the cubic term, holding the free state and background fixed. Let Π reverse all free perturbations and momenta. It preserves the free Gaussian vacuum and quadratic Hamiltonian, but flips the sign of the cubic vertex. In the interaction picture Π U(g) Π† = U(−g), including time ordering. For a parity-even measurement D,

    Tr[D U(g)ρ U(g)†] = Tr[D U(−g)ρ U(−g)†].

Hence the linear correction vanishes for every function of the free occupation numbers. A triple product of field signs is odd and can respond linearly. This argument concerns the global field inversion, not a reversal of spatial coordinates. It assumes a parity-invariant input and the specified cubic perturbation. It does not exclude effects of order g².

For Step 24's two-level exchange, take a fair memory independent of the triplet. Rotate only |1,000⟩ and |0,111⟩ by angle θ. Directly tracing over the triplet gives

    P(M = 0) = 1/2 + (sin² θ / 2) [P(000) − P(111)].

The coherences cannot change this population because the two initial memory values have no mutual coherence. For measured sign bits at θ = π/2 this becomes 1/2 + c_sign/8. An actual sign detector would need a measurement interaction, phase reference and storage. Feeding the outcomes into another register is an extra operation. No implementation or energetic cost is derived here.

## 5 · An exact test of what each detector sees

Isolate three real oscillators and consider the normalized state

    |ψ⟩ = (|000⟩ + x |111⟩) / √(1+x²)

with real x. At first order a cubic product of three distinct oscillator quadratures acting on their vacuum creates a three-excitation component. For unit-variance quadratures the third moment in this test state is 2x/(1+x²). Thus x ≈ κ/2 reproduces the first-order moment in this isolated description. Matching the moment does not determine the full multimode state. In particular x² must not be interpreted as the complete second-order inflationary particle population.

The following probabilities are exact for this two-component benchmark at full exchange. Write C = 2x/(1+x²).

| Preparation of the triplet for the memory | Probability memory reads 0 |
| --- | --- |
| Excitation basis | 1/(1+x²) |
| Signs of real field quadratures encoded in bits | 1/2 + (2/π)^(3/2) C/8 |
| Ideal local Hadamard rotation of each zero/one subspace | 1/2 + C/8 |

For a single oscillator, ⟨0|sgn X|1⟩ = √(2/π), because the first excited wave function is X times the ground-state wave function in these units. The sign experiment multiplies three such matrix elements. The Hadamard test uses a coherent rotation between different energies, so it presupposes a phase reference. Dephasing the state in the number basis erases both phase-sensitive signals and leaves the counts unchanged.

At x = 0 the number detector produces zero with certainty. That readiness comes from the assumed vacuum. For x = ±0.3 the number detector reads zero 91.74% of the time for either sign. The ideal sign detector changes from 46.50% to 53.50%. These are memory populations, not probabilities of correctly discovering a cosmological signal.

## 6 · Reproduction

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. The offline lab runs without a server. Node is optional for the interface tests.

    export OPENBLAS_NUM_THREADS=1
    python theory.py > benchmark.txt
    python detector.py
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- theory.py and triangles.csv contain 2,280 choices of triangle, polarization, slow-roll parameter and box. The column isolated_triad_population is κ²/4 in the isolated approximation only.
- verify.py independently constructs polarization tensors, integrates the three mode derivatives along three tilted contours, and compares 75 results with the formula. The largest absolute moment discrepancy was below 1.4 × 10⁻²³. integrals.csv records the comparisons. The long-wavelength limit was checked separately.
- detector.py and detector.csv check the 16-state memory operation. Additional checks include general mixed inputs, phase erasure, two noncommuting odd interactions and high-precision majority arithmetic. Numerical agreement tests implementation consistency. It does not validate the assumed detector in nature.
- check.js compared 2,280 field settings and 402 detector settings to the Python output, plus five buttons in a mock document. The static chart was inspected visually. Live browser layout was not tested.

## Where this leaves the initial-state question

A gravitational interaction can produce a connected three-point function without inserting that function as an initial correlation. This is a known result of inflationary perturbation theory. The detector comparison clarifies which part could act like the earlier statistical resource. The vacuum, background and phase-sensitive interface are still assumptions. The next physical test is a localized detector with its own dynamics and a specified physical ruler, which could separate genuine local information from a coordinate dilation.
