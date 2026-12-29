# Cosmic Origins · Can one dark Higgs do both jobs?

A charged scalar can give the dark photon a mass and split the masses of two heavy particles. That alone does not guarantee an observable interaction. The photon and dark photon must also couple to the same combinations of particles in a quantum loop.

This note tests three alternative models. All numerical values are hypothetical. The comparison value |ε| = 3.60 × 10⁻⁶ was an input to an earlier calculation. No experiment is assumed to have measured it.

![Bound for one extra heavy particle](higgs-mixing.png)

## Assumptions and conventions

Use natural units and masses in GeV. Let F₊ and F₋ be vectorlike Dirac fermions with electric charge −1, dark charges +1 and −1, no color and no weak isospin. Both start with mass parameter M = 2000. The previous calculation fixed the lighter mass at 2000. Fixing the mean here instead changes the inverse gap slightly.

Write the complex scalar in unitary gauge as S = (v + h)/√2. The term |D S|² contains (q gD v)² V²/2, so the dark photon mass is mV = |q| gD v before kinetic mixing. Set mV = 1, gD = 0.1155849137, α = 1/137.036, e = √(4πα) and C = e gD/(6π²). For |q| = 1 we obtain v = 8.652. A term S times a diagonal Dirac mass bilinear requires q = 0 because the bilinear is neutral. A neutral scalar alone cannot generate this gauge boson mass.

Use the finite one-loop threshold in vacuum at zero external momentum. Set independent kinetic mixing and other thresholds to zero at matching. If U diagonalizes the real symmetric positive mass matrix, the dark vertex rotates to Uᵀ QD U. The photon vertex remains proportional to the identity. Only diagonal entries wᵢ of the rotated dark vertex contribute since a single change of particle species cannot close the loop. Consequently

    |ε| = C |Σᵢ wᵢ ln(mᵢ/M)|.

The sum of the weights is zero, so replacing M inside the logarithm by a common reference scale leaves the result unchanged. The electric charge sign drops out of the absolute value.

## 1 · Charge two and direct mixing

A dark charge +2 permits y S F̄₊ F₋ plus its Hermitian conjugate. Use real y and equal left and right couplings. The matrix has equal diagonal masses M and both off-diagonal entries δ = y v/√2. Its eigenstates are (F₊ ± F₋)/√2 with masses M ± δ. Each contains equal contributions of opposite charge, so both diagonal weights vanish. The dark current connects the two distinct states while the photon preserves the state.

At y = 1 the gap is 6.118 GeV and the one-loop contribution is exactly zero. This argument relies on the specified symmetry. An independent diagonal mass difference changes it.

## 2 · Charge one and a higher-dimensional interaction

The gauge-invariant mass term (c/Λ)|S|²(F̄₊ F₊ − F̄₋ F₋) gives opposite diagonal shifts. The coefficient c breaks the interchange symmetry. With no other terms the resulting magnitudes are

    Δ = |c| v²/Λ
    |ε| = 2 C atanh(Δ/(2M))
    Δ_required = 2 M tanh(|ε_target|/(2C)).

For c = 1 and Λ = 10,000, the gap is 7.485 MeV and |ε| = 2.212 × 10⁻⁹. Matching the comparison value at fixed M requires Δ = 12.181 GeV and |c| ≈ 1627. That is far outside the order-one assumption. The model supplies no protection for equal initial masses once interchange symmetry is broken. Additional terms such as |S|² times the hypercharge and dark field strengths are also allowed.

For proton-only vector exchange and momentum transfer much smaller than mV, use the equivalent per-nucleon cross section for argon-40. Take dark matter mass 2.513, proton mass 0.93827 and reduced mass μ = mχ mp/(mχ + mp).

    σAr = 4 α μ² (18/40)² (gD ε / mV²)² × 0.389379 × 10⁻²⁷ cm²
    gD |ε| / mV² ≈ e |c|/(6π² Λ M)      for Δ ≪ M.

Both gD and mV cancel at leading order when c, Λ and M are fixed. The cross section is 7.02 × 10⁻⁵⁰ cm², about 2.65 million times smaller than the earlier illustrative 1.86 × 10⁻⁴³ cm². This comparison concerns cross sections. Event counts require a halo distribution, exposure and detector response.

## 3 · Charge one and an extra fermion

Add a vectorlike fermion E₀ with the same electric charge, zero dark charge and mass parameter N ≥ M. Couple only F₊ to E₀ through y S F̄₊ E₀ plus its Hermitian conjugate. This is a separate example with real symmetric couplings. No dimension-five operator is added by hand. The F₋ mass stays at M. The F₊ and E₀ block B has diagonal entries M, N and off-diagonal entries x = y v/√2. Require |x| < M, which makes B positive for every N ≥ M.

### Proof of the bound

The two eigenvalues of B contribute with weights equal to their F₊ fractions. The F₋ term gives the reference logarithm. By spectral decomposition the positive mixing magnitude divided by C equals the following expression, with the logarithms taken in common mass units.

    ln M − [ln B]₁₁
      = ∫₀^∞ ([(B + t I)⁻¹]₁₁ − 1/(M+t)) dt
      = ∫₀^∞ x² / {(M+t)[(M+t)(N+t) − x²]} dt.

The first equality follows by integrating each scalar eigenvalue separately. The second follows by inverting the two-by-two matrix. The integrand is nonnegative and decreases with N for x ≠ 0. Thus the largest mixing occurs at N = M. At that point the eigenvalues are M ± x with equal weights. Their logarithmic average gives the exact one-loop bound

    |ε| ≤ −(C/2) ln[1 − y² v²/(2 M²)].

At y = 1 this yields |ε| ≤ 2.765 × 10⁻⁹ and σAr ≤ 1.097 × 10⁻⁴⁹ cm². Increasing N only decreases the contribution. Formally reaching the earlier target requires

    |y| ≥ (√2 M/v) √[1 − exp(−2 |ε_target|/C)] ≈ 35.97.

At that point y²/(16π²) ≈ 8.19, so an expansion in small loop corrections is unreliable. This extrapolation diagnoses a limitation of the calculation. It gives no prediction about the strongly coupled theory.

## What remains open

The bound applies to the stated mass matrix and its one-loop contribution. Unequal renormalized masses, additional fields, independent mixing, or other interactions can change the answer. Coupling E₀ to only one messenger also breaks interchange symmetry. Radiative corrections to the assumed equal masses deserve a separate test. A physical model needs viable decays of the electrically charged particles and a consistent thermal evolution including the dark Higgs. The earlier abundance calculation has not been validated for this altered sector. These results establish neither a common cosmological origin nor the identity of dark matter.

## Reproduce

Run `python higgs.py` with Python 3, NumPy, SciPy and Matplotlib. The script writes results.txt, scan.csv and higgs-mixing.png. It checks the charge rotation, the inverse gap and the small-gap scattering formula. It compares mass diagonalization with numerical integration at four couplings and 101 mass parameters each. The change of variable s = M/(M+t) makes the integral finite in range. The largest relative difference was 4.06 × 10⁻⁹. The proof extends beyond the plotted interval.

## Sources for the starting physics

- [T. G. Rizzo, Eqs. 1–2](https://arxiv.org/pdf/2511.13632#page=2) gives the fermion threshold and charge cancellation condition.
- [K. Tewary, S. Biswas and S. Verma, Sec. II](https://arxiv.org/pdf/2511.00578#page=5) gives the charge-one dark Higgs mass convention and the possible independent kinetic term.
- [H. Davoudiasl et al., Eq. 12](https://arxiv.org/pdf/1008.2399#page=4) gives the proton-coupled scattering dependence. Here ε denotes mixing with the low-energy photon.

The three tests, parameter choices and integral bound above are calculations for this note. The references supply their starting framework.
