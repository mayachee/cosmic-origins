# Cosmic Origins · Can symmetric laws produce unequal interactions?

**Yes, in a classical model.** I constructed a symmetric potential in which choosing a lowest-energy state makes one interaction carrier heavy. The two underlying couplings stay equal. A low-energy experiment sees one interaction much more readily than the other. The calculation also reveals a large sensitivity to heavy particles, which weakens this example as an explanation of the physical scales.

![Two branches and the size of the scalar corrections](symmetry-breaking.png)

## 1. What we added

The earlier model assumed an extra interaction for just one of two heavy fermions F₊ and F₋. This extension gives both fermions the same interaction strength y. A pair of new real, neutral scalars X₊ and X₋ determines which interaction remains active. A pair of complex scalars S₊ and S₋ carries dark charge +1 and −1 respectively. All four scalars are Standard Model singlets.

F₊ and F₋ are vectorlike fermions with dark charge ±1. E₀ is a vectorlike fermion with zero dark charge. All three are colorless weak singlets with electric charge −1. The scalar interaction is

    −L_Y = y (S₊ F̄₊ E₀ + S₋ F̄₋ E₀) + Hermitian conjugate.

Exchanging + and − and reversing the dark gauge field leaves this sector invariant. E₀ remains fixed. Assume the rest of the model respects this operation. Impose independent sign flips of the X fields, forbidding linear X couplings to fermion masses. One may give each S and its corresponding F a common independent phase rotation to forbid S₊S₋ terms. We choose a particular set of quartics. Symmetry alone does not fix them. The ingredients are inspired by [asymmetric symmetry breaking in mirror sectors](https://doi.org/10.1103/PhysRevD.97.103510), Sec. III. The potential and benchmarks below are a toy construction.

## 2. Proof of asymmetric minima

Choose positive λX, κ, λS, ρ, f and v. In natural units the potential is

    V = λX/4 (X₊² + X₋² − f²)² + κ/2 X₊² X₋²
      + λS (|S₊|² + |S₋|² − v²/2)²
      + ρ (X₊² |S₋|² + X₋² |S₊|²).

Every term is nonnegative. Setting all four terms to zero gives exactly two branches, each with two choices of sign for the active X, up to the dark gauge phase.

| Branch | X₊ | X₋ | Magnitude of S₊ | Magnitude of S₋ |
|---|---:|---:|---:|---:|
| A | ±f | 0 | v/√2 | 0 |
| B | 0 | ±f | 0 | v/√2 |

These are global minima of the stated classical potential. Both carry the same energy. For canonical real components the six curvature eigenvalues are

    2λX f²,  κ f² + ρ v²,  2λS v²,  0,  ρ f²,  ρ f².

The zero is the gauge phase absorbed by the dark photon. All five physical scalar curvatures are positive. The figure follows X = f(cos θ, sin θ) and S = v(cos θ, sin θ)/√2, with real S. The energy along this path divided by f⁴ is (κ + 2ρ v²/f²) sin²(2θ)/8. This is one path between vacua. No transition rate or minimum-energy path is inferred.

## 3. Recovering the previous calculation

Set λX = λS = 0.5, κ = ρ = 1, f = 200 TeV and v = 1 GeV/gD = 8.652 GeV for gD = 0.1155849137. In A the scalar S₋ has mass √ρ f = 200 TeV. At energies well below this, S₋ exchange is suppressed and S₊ remains active. In B the roles reverse. The dark photon mass gD v is the same in both vacua.

At the heavy threshold assume equal tree-level fermion parameters M = 2 TeV and zero independent mixing. Symmetry enforces equality for the paired fermions before breaking. Setting E₀ to the same mass is an extra choice. Neglect finite matching effects and keep only the leading logarithm from f to M, with fixed couplings and v ≪ M. Both sectors cancel in the symmetric high-energy running. Use the previous fermion mass and mixing equations with s = +1 in A and −1 in B.

    t = y² ln(f/M)/(16π²)
    C = e gD/(6π²),  e² = 4π/137.036
    Δ = M₋ − M₊ ≈ s 3Mt
    ε ≈ s (3Ct − 1.5Ct) = s 1.5Ct.

The first term comes from the running mass difference. The second is direct running of kinetic mixing. See [Schienbein et al., Eq. 5.44](https://arxiv.org/pdf/1809.06797#page=12), [Rizzo, Eqs. 1–2](https://arxiv.org/pdf/2511.13632#page=2) and [Luo and Xiao, Eqs. 22–23](https://arxiv.org/pdf/hep-ph/0212152#page=3). The sign depends on how the dark gauge field is defined. It cannot distinguish the branches in an observable proportional to ε².

With y = 0.4, the estimate is |ε| ≈ 4.14 × 10⁻⁶. Fitting the earlier illustrative |ε| = 3.6 × 10⁻⁶ gives y ≈ 0.37314 and |Δ| ≈ 24.36 GeV. The gap describes running mass parameters. These are conditional estimates that presume the light scale is maintained. Neither the chosen mixing nor the scale f was inferred from data.

## 4. A large quantum correction

In A define z = |S₊|² and take X₊ = f, X₋ = S₋ = 0. The tree-level coefficient of z is −λS v². The squared masses of the heavy real X₋ mode and the two real S₋ modes in this background are

    H_X(z) = κ f² + 2ρ z
    H_S(z) = ρ f² − λS v² + 2λS z.

For each real scalar the one-loop contribution in the modified minimal subtraction scheme is H²[ln(H/Q²) − 3/2]/(64π²), using H for the mass squared. See [Martin, Eq. 3.2](https://arxiv.org/pdf/hep-ph/0111209#page=12). Differentiating at z = 0 gives

    δm² = Σᵢ nᵢ Hᵢ(0) Hᵢ′(0) [ln(Hᵢ(0)/Q²) − 1] / (32π²).

Use Q = f and multiplicities 1 and 2. The two terms add with the same sign.

| Contribution to the coefficient of z | GeV² |
|---|---:|
| Desired tree value | −37.43 |
| Heavy neutral scalar | −253,302,959 |
| Heavy charged scalar pair of real modes | −253,302,959 |

The magnitude of these two corrections together is about **13.5 million times** the desired tree coefficient. Without compensating effects the small light scale cannot be trusted. Even the S₋ contribution alone divided by λS v² approaches 2f²/(16π²v²) for ρ = 1 and f ≫ v. Decreasing λS alone therefore does little to fix the relative sensitivity in this potential.

This is a scheme- and scale-dependent diagnostic for this example. It is neither a measured mass nor a universal lower bound on fine tuning. Other loop effects, allowed counterterms and additional fields could change the result. The classical proof does not establish the minima of a fully corrected quantum theory.

## 5. What remains to be explained

A better model would protect the small scale, calculate finite matching at both heavy thresholds and provide acceptable decays for the heavy charged particles. Breaking exact discrete symmetries can produce cosmological domain walls if different vacua populate different regions. Their formation depends on the thermal history. See [Saikawa's review](https://arxiv.org/abs/1703.02576). No thermal history has been calculated here.

The + and − labels refer to two different Dirac species with opposite dark charges. They are not a particle and its antiparticle. Selecting one branch does not prove baryogenesis, a shared cosmic origin or the discovery of dark matter.

## Reproduce

Use Python 3 with NumPy, SymPy and Matplotlib. Run `python symmetry.py` for the symbolic checks and branches.csv. Run `python figure.py` for the plot. The supplied radiative.py provides the earlier matrix calculation. The script checks the symmetry, gradients and Hessians, derives the scalar coefficient and compares the leading logs with explicit matrix contractions. The 40 rows cover both signs, five heavy scales and four coupling choices. The numerical checks verify the implementation within the assumptions.
