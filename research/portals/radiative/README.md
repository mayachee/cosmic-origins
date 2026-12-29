# Cosmic Origins · Can quantum corrections split equal masses?

**Yes, if the interactions distinguish the particles.** In this example, giving only one particle an extra interaction generates a mass difference. Giving both the mirrored interaction makes the difference vanish. The source of asymmetry is our choice of couplings. Whether nature makes this choice remains unknown.

Open **radiative-mixing.html** locally. Select **Fit earlier assumption**, then toggle **Give both particles the same interaction**. The chart shows contributions to the interaction between photons and hypothetical dark photons, in parts per million.

## What changed from the earlier studies

The earlier mass-gap calculator treated the two masses as known and used a one-loop threshold. The previous dark Higgs example compared mass matrices at a single scale. Here we set equal masses at a higher energy Λ and ask how the parameters change when we describe lower-energy physics. This change with energy is called running. It describes the same theory at different resolutions. It is not evolution in cosmic time.

The earlier one-loop bound on the contribution from the dark Higgs vacuum value still applies to the specific equal-diagonal-mass calculation. Here quantum corrections also change those diagonal masses and generate kinetic mixing directly. Both new effects survive in the limit of a small scalar vacuum value.

## Assumptions

Take three colorless, weak-singlet vectorlike Dirac fermions F₊, F₋, E₀. Their electric charges are all −1. Their dark charges are +1, −1 and 0. The complex scalar S has dark charge +1 and no Standard Model charge. Include the real scalar interaction y S F̄₊ E₀ and its Hermitian conjugate, with identical left and right couplings. There is no such term for F₋ in the main calculation.

At Λ impose equal renormalized mass parameters M = 2 TeV for all three fermions and zero independent kinetic mixing. This boundary condition is an assumption. The chosen Yukawa coupling already distinguishes F₊ from F₋, so it does not protect initial equality. Use a common matching scale M, mass-independent subtraction and fixed couplings for the first logarithmic term. Ignore the small symmetry-breaking scale relative to M in these terms. For the weak-singlet fermions, use hypercharge above the electroweak scale and project the mixing onto the photon with gY cos θW = e. We use e = √(4π/137.036) and gD = 0.1155849137 as illustrative fixed inputs.

Define K = 16π², C = e gD/(6π²), L = ln(Λ/M) and t = y² L/K. The signed photon mixing convention is ε = −ξ after projection, where the kinetic cross term is −ξ Fμν Vμν / 2. Reversing the dark field reverses both contributions.

## Derivation

### 1. Running masses

Apply [Schienbein et al., Eq. 5.44](https://arxiv.org/pdf/1809.06797#page=12). The matrix exercise is implemented in radiative.py in a six-component Weyl basis. The external wave functions give y² M₊. A mass insertion on the internal fermion line gives 2 y² N, where N is the E₀ mass. The gauge corrections at equal masses are identical for F₊ and F₋ because their squared charges agree. Thus, at the starting point,

    K d(M₊ − M₋)/d ln μ = y²(M₊ + 2N) = 3 y² M.

Integrating downward from Λ to M gives the running difference Δ = M₋ − M₊ ≈ 3Mt. This is a difference of diagonal parameters in the interaction basis. A physical mass difference between propagating particles requires diagonalization and finite pole-mass corrections.

### 2. Mixing from the mass difference

The charged pair gives the one-loop threshold [Rizzo, Eqs. 1–2](https://arxiv.org/pdf/2511.13632#page=2). With the above sign convention,

    ε_gap = C ln(M₋/M₊) ≈ C Δ/M = 3Ct.

The gap is already a one-loop effect. Inserting it into another loop produces a two-loop term. A calculation that stops here misses a second contribution of the same order.

### 3. Direct running of mixing

Use [Luo and Xiao, Eqs. 22–23](https://arxiv.org/pdf/hep-ph/0212152#page=3) with κ = 1/2 for Weyl fermions and vanishing initial ξ. The one-loop mixed charge trace is zero. Pure gauge sources cancel for the two opposite charges. The scalar is neutral under hypercharge. For real scalar components indexed by a, Yukawa matrices Yᵃ and charge matrices QY and QD, the surviving trace is

    Σₐ Tr(Yᵃ Yᵃ† QY QD) = −2 y².

Each of the two F₊ Weyl fields contributes −y². The E₀ fields carry zero dark charge. Consequently dξ/d ln μ after projection is −4 e gD y²/K². Integrating downward and converting to ε gives

    ε_direct = −4 e gD y² L/K² = −(3/2)Ct.
    ε_total ≈ ε_gap + ε_direct = (3/2)Ct = C Δ/(2M).

The cancellation by half is specific to this choice of masses and couplings. The split into terms uses the stated convention with a common threshold. The calculation gives the coefficient of the large logarithm only.

## Results and a check against the earlier target

For y = 0.4 and Λ = 200 TeV the running gap is about 28.0 GeV. The two contributions are +8.27 and −4.14 parts per million, giving 4.14 parts per million after rounding. Rounding is applied to each number independently.

To reproduce the hypothetical comparison value |ε| = 3.6 × 10⁻⁶ we can instead fit y.

| Λ | Fitted y | Running gap in GeV |
|---:|---:|---:|
| 20 TeV | 0.5277 | 24.36 |
| 200 TeV | 0.3731 | 24.36 |
| 2,000 TeV | 0.3047 | 24.36 |

The comparison value fixes y² ln(Λ/M) at this order. It cannot determine y and Λ separately. At the fitted points the mass contribution is +7.2 × 10⁻⁶ and the direct contribution is −3.6 × 10⁻⁶. The original calculator needed about 12.22 GeV with a fixed lighter mass and only the one-loop threshold. The factor of about two here comes from the direct term. Small differences also arise from linearizing the logarithm. The earlier 3.6 × 10⁻⁶ was a model input. It has no status as an observed value.

## Reliability and next test

These estimates omit finite two-loop matching contributions, higher-order running, and finite mass corrections. The finite one-loop term from the scalar vacuum value in the previous equal-mass example would be about 3.85 × 10⁻¹⁰ at the 200 TeV fitted point. Its smallness does not bound the uncalculated finite two-loop terms. A shorter energy range reduces the reason to expect logarithms to dominate. No precision error bar follows from these tests.

A free initial mixing would shift the answer directly. An initial 1 GeV diagonal gap would shift ε by about 2.96 × 10⁻⁷ at leading order. The next physical test is to calculate the finite matching terms and check that changing the intermediate matching scale leaves the combined result stable at the calculated order. A separate high-energy explanation is needed for the initial conditions. No particle detection, baryon asymmetry or cosmological history has been inferred from this calculation.

## Reproduce

Run `python radiative.py` with NumPy installed. It generates scan.csv. The accompanying results.txt records a sample run. For 56 choices the script compares the short formulas to explicit Weyl matrix contractions. It also tests the mirror interaction y S* F̄₋ E₀ plus its conjugate and checks seven inverse fits. Run `node check-html.js` to check the interactive calculations against the CSV using a simulated page. These are algebra and code checks. They do not independently establish the field theory or validate its physical assumptions.
