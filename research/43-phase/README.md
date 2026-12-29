# Cosmic Origins 43 · Does a shift symmetry protect the matter preference?

**Only partially in this example.** The proposed interaction removes the phase dependence of the divergent terms in the one-loop fermion potential. A finite correction still favors an angle that gives no matter excess. A much larger symmetry scale allows two opposite excesses again. Selecting the one we observe remains an open question.

![The field's energy before and after including the finite correction](vacuum-angle.png)

Each curve shows the energy of a uniform field at zero temperature. Lower points are energetically preferred. Each panel rescales its own vertical axis. The curves do not simulate motion during inflation or reheating.

## 1 · What changes from Step 42?

Step 42 used a polynomial scalar with a cold field value of 10¹² GeV, a mass parameter of 3.9613 GeV and a local small-oscillation mass of 5.6021 GeV. Its quartic was 1.57 × 10⁻²³. Here we test a different, periodic theory. All energies are in GeV. Let S = Fθ be a canonically normalized angular field, where θ is a dimensionless angle and F is the radius in field space. The old vacuum displacement and the new F have different meanings. Using F = 10¹² for the first test compares scales only.

If θ can shift by any constant without changing the physics, its potential must be constant. Small explicit violations of that symmetry can give it a small mass. This is the idea of a pseudo-Goldstone boson. Use a trial tree potential with charge conjugation and parity (CP) acting as θ → −θ,

    V₀ = m² F² (cos θ − z₀)²,    z₀ = cos(π/4),    m = 5.60207.

This assumes two equally deep minima at ±45°. It matches Step 42's local mass before quantum corrections. The local quartic defined as V''''(S)/6 is −m²/(6F²) at those points. Its small magnitude follows from m/F. Its sign differs from the old quartic. Stability follows from the full periodic potential. The model assumes the tree mass and angle, and does not explain the origin of this explicit breaking.

## 2 · A testable symmetry in the interaction

Replace the Step 42 mass mixing by a phase with constant magnitude, remove the direct decay couplings of N₁ and N₂, and couple both particles to a common heavy fermion pair P and Pᶜ. Use a unit coupling of Pᶜ to the equal-multiplicity light channels LH and X_dark φ. In the basis (N₁, N₂, P, Pᶜ) the symmetric Weyl mass matrix is

```math
\mathcal M(\theta)=
\begin{pmatrix}
M_1 & 0 & X e^{i\theta} & 0 \\
0 & M_2 & Y & 0 \\
X e^{i\theta} & Y & 0 & D \\
0 & 0 & D & 0
\end{pmatrix}.
```

X and Y denote real mass mixings. With X = 0 the phase disappears. With Y = 0 a rephasing of P and Pᶜ removes it from the mass matrix. With both present, the heavy fermion spectrum can depend on θ. This is a concrete example of symmetry breaking that requires several couplings. The symmetry argument here concerns this fermion contribution. The scalar potential already breaks the shift symmetry.

Set M₁ = 10¹², D = 10¹⁴, M₂ = 1.18893 × 10¹³ and Y = 4.32484 × 10¹³. At X = 0 the latter two give a second mass eigenstate with mass 10¹³ and light-channel coupling magnitude 0.4. Choose X = 595944 to match Step 42's two-body coupling 5.97024 × 10⁻⁹ at θ = 45°. The small mixing X/D is an input.

## 3 · Derivation of the finite correction

Write s for Euclidean momentum squared in physical units, H = ℳ†ℳ, c = cos(2θ), P(s,c) = det(s I + H). Expanding the determinant gives the exact identity

    P(s,c) = P(s,1) + B s (c−1),       B = 2 M₁ M₂ X² Y².

For example, the coefficient of s is det(H) Tr(H⁻¹). The phase-sensitive entry of ℳ⁻¹ is (X² exp(2iθ)/M₁ + Y²/M₂)/D² in the last diagonal position. Its squared magnitude produces the interference term. The coefficients of s³ and s² are phase independent, as is det H. The one-loop potential difference for four Weyl fermions is

    ΔV(c) = −1/(16π²) ∫₀^∞ s ln[P(s,c)/P(s,1)] ds
    A(c) = −dΔV/dc = B/(16π²) ∫₀^∞ s²/P(s,c) ds > 0.

The integrand in the second line falls as 1/s² at large s and is finite at zero. The result has no phase-dependent ultraviolet divergence. Since A is positive, increasing cos(2θ) lowers the energy. The fermions prefer θ = 0 or π, both CP conserving. The tree term favors 0 over π.

Numerical evaluation gives A(1) = 8.13756 × 10³³ GeV⁴. A(−1) agrees to the displayed precision. The scripts use the full determinant for the minima. The figure uses the leading cosine, indistinguishable at this precision. The symbol s in symmetry.py is rescaled by D² to keep the numerical problem well conditioned.

An independent calculation uses the eigenvalues xⱼ of H and the potential −Σ xⱼ²[ln(xⱼ/μ²)−3/2]/(32π²). Differences agree within 10⁻¹² relative error at five test angles and three subtraction scales using 65-digit arithmetic. This check is important because the phase dependence is tiny compared with the overall vacuum energy.

## 4 · When do opposite minima survive?

At θ = 0, the second derivative with respect to the canonical field is

    V''(0) = −2 m²(1−z₀) + 4 A(1)/F².

The positive term at F = 10¹² corresponds to a curvature mass of 180417 GeV. This is about a billion times the target mass squared when compared in squared units. The previous power-counting estimate for a different interaction is not used.

For z = cos θ ≥ 0, the nonzero minimum solves

    2 m² F² (z−z₀) = 4 z A(2z²−1).

Negative z is disfavored relative to positive z of the same magnitude. Dividing by 2z shows that the left side m²F²(1−z₀/z) increases with z, while 2A(2z²−1) decreases. Thus there is one interior root in z₀ < z < 1 exactly when

    F > Fcrit = √[2 A(1)/(m²(1−z₀))] = 4.208 × 10¹⁶ GeV.

Below this threshold the global minimum is at θ = 0 modulo 2π. Above it the two signs ±θ have equal energy. This is a statement about the specified potential at fixed X and Y. Varying F holds the masses fixed, including X, and changes the interactions of the canonically normalized phase.

## 5 · Does a minimum produce the required excess?

Diagonalize UᵀℳU = diag(mⱼ) with mⱼ positive and take hⱼ = U₄ⱼ. For two identical channels, use the leading hierarchical decay expression summed over virtual heavier states,

    ε_L = ε_D = 3m₁/(32π) Im[(h₁*²/|h₁|²) Σⱼ hⱼ²/mⱼ].

The j = 1 term has zero imaginary part. The sum is independently checked against (ℳ⁻¹)₄₄. Use Step 42's fixed parent yield 7.04399 × 10⁻⁷, baryon conversion −28/79 and required lepton source −3.48401 × 10⁻⁴. Ratios in scan.csv use the positive angle branch. The opposite branch reverses both charges.

| Test | F in GeV | Angle | Predicted source / required source |
|---|---:|---:|---:|
| Assumed tree minimum, corrections omitted | 10¹² | +45° | 1.347 |
| Corrected minimum at same scale | 10¹² | 0° | 0 |
| Fixed X, source fitted | 4.832 × 10¹⁶ | +24.64° | 1 |
| Both X and F adjusted | 4.783 × 10¹⁶ | +24.64° | 1 |

The fixed-X fit changes the two-body width by 2.07%. The joint fit uses X = 589871 GeV to match that width too. The resulting canonical displacement is 2.057 × 10¹⁶ GeV. The corrected local mass is about 2.91 GeV and the local quartic is approximately +6.34 × 10⁻³³. Neither is the original Step 42 value. This example fits two inputs with two parameters. It predicts neither the amount nor the sign independently.

## 6 · What is still missing?

This is a zero-temperature fermion-loop test, with an assumed explicit tree potential. Additional allowed terms, a radial field, higher loops, and the dynamics that generate the tree potential could change the result. A moving field could generate a transient source even if the lowest-energy configuration is symmetric. The calculation omits real scalar radiation from the width, thermal evolution, washout and charge transfer. Step 42's emission result cannot be copied to these different interactions. A net dark charge alone does not determine the dark matter density.

The next test is to follow the angular field through inflation and reheating. At the fitted F, quantum fluctuations and the time needed to depart from the unstable origin must be compared with the available expansion. A local minimum by itself supplies no evidence that our observable region reached it.

## Reproduce

Use Python 3, NumPy, SciPy, mpmath and Matplotlib. Run from the extracted directory.

```sh
python symmetry.py > results.txt
python verify.py > checks.txt
python plot.py
```

The scan holds X fixed. The final joint fit is in checks.txt. The tests include eigenvalue and determinant methods, phase reversal, minimization and the leading two-body normalization.

## Physics references

- [Barbieri et al., Eq. 2](https://arxiv.org/pdf/hep-ph/0505124#page=3) gives a related pseudo-Goldstone potential from Majorana masses.
- [Schmaltz and Tucker-Smith](https://arxiv.org/abs/hep-ph/0502182) review symmetry protection that depends on several couplings.
- [Falkowski, Ruderman and Volansky, Eqs. 2.3–2.4](https://arxiv.org/pdf/1101.4936#page=8) give the two-sector source used in the hierarchical approximation.

The specific matrix, potential and numerical examples above are model tests for this project. The papers do not establish this model as the origin of cosmic matter.
