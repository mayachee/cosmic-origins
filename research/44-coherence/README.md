# Cosmic Origins 44 · Can fluctuations give a whole region one sign?

**Yes in the tested model. The equations give exactly the same chance to the opposite sign.** A sudden early instability gave a single sign on all sampled sites in 6,155 of 8,192 trials. Delaying the onset by two e-folds gave only 17 such regions out of 4,096. A separate bound checks the space between sites in the initial Gaussian field. The calculations do not assign a probability to our actual universe.

![Three central slices and the strong dependence on timing](one-sign.png)

## 1 · What was tested?

Step 43 fitted a uniform positive minimum to the required charge excess and the leading decay rate. The fit had an equally good mirror solution with the opposite excess. This step keeps that fit and asks whether the same sign can fill a region as large as our observable universe, without choosing a sign in advance.

Use the leading cosine form of the periodic potential including the Step 43 fermion correction, shifted to zero at the minima. Write θ = S/F, with S the canonical field. In natural units, energies are in GeV.

    F = 4.7832159 × 10¹⁶,   X = 589870.626,   H = 0.495158
    θᵥ = 24.6381° = 0.430016 radians,   z = cos θᵥ
    V/F² = κ (cos θ − z)²,   κ = (5.60207)² cos(π/4)/z.

The small-oscillation mass near a minimum is 2.913 GeV. The curvature at the origin is negative, −μ² = −2κ(1−z), with μ = 2.1084 GeV. The potential barrier is 0.0106% of the reference inflationary energy density. Treat this field as a spectator in a fixed expansion history.

Adopt Step 37's reference inflation duration of 46.5583 e-folds and horizon exit at N = 2.29216. This maps the reference observable sphere to radius R = exp(−2.29216) = 0.10105 in units of 1/H at the beginning. Use a nearly flat, constant-H approximation. At a delay Δ the physical radius in these units is R exp(Δ). Each delayed experiment prepares the same spectrum in local physical units at onset, leaving 46.5583 − Δ e-folds. This compares separate preparations. It does not derive the start time or evolve an earlier phase through the delay.

## 2 · Generate a symmetric seed

At onset, switch from a stable field to the unstable potential. Choose a zero-mean Gaussian initial state with initial mass H and no homogeneous offset. For K = initial physical wave number divided by H and N counted from onset, the normalized mode u = √(2k³) δSₖ/H, with initial scale factor one, obeys

    u″ + 3u′ + [K² exp(−2N) − μ²/H²] u = 0
    ω = √(K²+1),    u(0) = K√(K/ω),    u′(0) = (−1−iω)u(0).

This is a chosen finite-time vacuum prescription. It differs from assuming the field spent an infinite past in the unstable phase. Define ν = √(9/4+μ²/H²) = 4.51451 and α = ν−3/2 = 3.01451. Matching the two Bessel solutions gives u ≈ G(K) exp(αN), where

    G = 2^(ν−1) Γ(ν) u(0) K^(−ν) [(1/2−iω) Jν(K) + K Jν′(K)].

Use the growing part as a classical Gaussian field with spectrum P = H² |G|²/(4π²) on 1 ≤ K ≤ 256. Its RMS coefficient is 0.09509 GeV. The covariance at distance r is the integral of P sin(Kr)/(Kr) over d ln K. This is a finite-band estimate of an amplified field. It omits the homogeneous mode, continuous short-scale quantum noise after the handoff and a physical decoherence mechanism.

At N = 8, the RMS difference between the exact modes and the growing approximation divided by the growing RMS is about 1.35 × 10⁻⁷. The RMS gradient force relative to the linear instability term is about 1.04 × 10⁻⁷. The largest handoff angle in the samples is below 3 × 10⁻⁷ radians. Neither approximation is reliable pointwise right on a zero surface.

## 3 · What the simulations count

Sample the covariance on the integer points inside a ball of grid radius eight, including the boundary. There are 2,109 sites. Add 10⁻¹² to the normalized covariance diagonal for Cholesky stability. A physical sign is counted once per site, without imposing a mirror copy. Step 43's convention associates positive angles with positive baryon excess. Uniformity means every sampled sign agrees. The figure displays the first qualifying example of each type in the first batch, using the central slice.

| Delay in e-folds | Trials | All matter | All antimatter | Mixed | Single sign |
|---:|---:|---:|---:|---:|---:|
| 0 | 8,192 | 3,083 | 3,072 | 2,037 | 75.13% |
| 1 | 4,096 | 738 | 730 | 2,628 | 35.84% |
| 2 | 4,096 | 9 | 8 | 4,079 | 0.42% |
| 2.29216 | 4,096 | 0 | 0 | 4,096 | 0 observed |

The early single-sign fraction has a Monte Carlo standard error of about 0.48 percentage points. The same trials at 257 sites give 76.31%. Raising the minimum wave number from 1 to 4 reduces agreement to 63.62%. Other sensitivity checks and seeds are in survey.csv. The exact two-point agreement for diametrically opposite sites is 1 − arccos(ρ)/π for Gaussian correlation ρ. The early experiment gives 87.38% analytically and 87.46% in the sample. Agreement of one pair is weaker than agreement everywhere.

**An exact sign result.** The seed probability measure is invariant under S → −S. Evolution in the even potential, including the sign-even parent energy below, maps sign-reversed initial conditions to sign-reversed solutions. The source is odd under this transformation. Consequently P(all positive) = P(all negative) and the ensemble mean signed source is zero. Conditional on having one sign, each direction has probability 1/2. No slight imbalance in a finite random sample changes this result. A particular region can still have a large excess.

## 4 · Checking the gaps between sampled points

This check applies to the continuous, band-limited Gaussian growing coefficient before nonlinear evolution. It excludes artificial diagonal noise. Normalize its variance to one and write s² = ⟨K²⟩/3 and h = ⟨K⁴⟩/5, averaging with P d ln K. Denote the sphere radius by r. In the early case, s = 1.99416 and h = 56.3911.

For a smooth nondegenerate field f, consider the top and bottom of its zero set in the closed ball along the third axis. If there are both signs, there are at least two extrema with probability one. An interior extremum solves f = f₁ = f₂ = 0. A boundary extremum solves f = Dφ f = 0, where Dφ is the unit azimuthal derivative. Fixed poles are almost surely nonzero. Degenerate contacts have zero probability for this smooth spectrum. Count all such candidates, even those that are not extrema. The probability of mixed signs is at most half the expected count.

Use the Kac–Rice root counting formula. In the interior the absolute Jacobian at a root is |f₃| |f₁₁ f₂₂ − f₁₂²|. The gradient is independent of the field and Hessian. Conditional on f = 0, the diagonal second derivatives have variance h−s⁴ and f₁₂ has variance h/3. Cauchy–Schwarz gives the following upper bound on the interior mean count.

    I ≤ (4πr³/3) (h−s⁴+h/3)/(2π²s).

On the boundary at polar angle t, the absolute Jacobian is |gₜ (fφφ − gᵣ/r − gₜ cot(t)/r)|. Here g denotes the unit-direction gradient and fφφ is the Euclidean Hessian component in the unit azimuthal direction. The last two terms differentiate the moving azimuthal basis. Use the conditional bivariate Gaussian absolute product moment with

    v(t) = √[(h−s⁴) sin²(t) + (s/r)²],     c(t) = −s cos(t)/(r v(t)).
    B = (2r²/π) ∫₀^π v(t) [√(1−c²) + c arcsin(c)] dt.

The interior bound is 0.00652 and the boundary mean is 0.52191. The resulting analytic inequalities with numerically evaluated integrals are

    1 − (I_bound+B)/2 ≤ P(one sign throughout the continuous seed) ≤ P(opposite ends agree)
    0.7358 ≲ P(one sign throughout the continuous seed) ≲ 0.8738.

This interval is a model bound, not a confidence interval. The lower limit is approximately 0.7358 for upper wave-number cutoffs 128, 256 and 512. It weakens for a delayed transition. It does not prove that no new domains arise later.

## 5 · Nonlinear evolution and a check with neighboring sites

Neglect spatial gradients first. The local nonlinear equation is

    θ″ + 3θ′ = (2κ/H²) sin θ (cos θ − z).

Start on the growing solution θ′ ≈ αθ. The energy per F² is H²θ′²/2 + κ(cos θ−z)². Its e-fold derivative is −3H²θ′². Initially it is below the barrier by 3H²αθ²/2 to leading order for nonzero small θ. Dissipation prevents crossing back through zero in this approximation. This explains why the sign count can be obtained from the seed. The time of departure from the top depends on its amplitude. An RMS seed first reaches 90% of the vacuum angle at N = 13.28. A seed 100 times smaller reaches it at 14.81. The field can be correlated well before it settles.

For an independent spatial check, lattice.py adds exp(−2N) times a nearest-neighbor Laplacian to the right-hand side, with no flux across the spherical boundary. It evolves the first 24 early and 24 two-e-fold-delay trials from N = 8 to 23. No site changed sign in these 101,232 site comparisons. Halving the time step in six trials per group gave the same classifications. This limited test cannot resolve thin walls, excluded wavelengths or outside influences.

## 6 · Reheating and the survival of the decay source

Assume the selected well has settled by the end of inflation. The energy test allows a starting residual of 10⁻²² of the barrier, above the numerical residuals in the tested amplitude ranges. The threshold is an allowance, not a measurement of such tiny oscillations. Step 33 supplies the reheating expansion and reference decay history. Step 43 supplies the lightest heavy mass m₁(θ). Treat the parent population as nonrelativistic and neglect gradients inside settled regions.

    E = F² θ̇²/2 + V + n(t) [m₁(θ)−m₁(0)]
    dE/dt = −3H(t) F² θ̇² + ṅ(t) [m₁(θ)−m₁(0)] ≤ 0.

The mass is smallest at 0. In Step 43's polynomial P(s,c) with c = cos 2θ, the first root s = −m₁² gives d(m₁²)/dc = −B m₁² / ∏ⱼ₍ⱼ>₁₎(mⱼ²−m₁²) < 0. The largest change of m₁ is 1.106 × 10⁻⁶ GeV on a mass of 10¹² GeV. With initial number density bounded by ρᵢ/m₁(0), the parent contribution is at most 1.042 × 10⁻¹⁴ of the barrier. The positive branch stays within about 2.3 × 10⁻⁸ radians of θᵥ under this energy bound. Sampling the decay source over that interval gives ratios within 4 × 10⁻⁸ of the fitted value. The negative branch gives the opposite excess.

With no washout and the reference exponential decay weight exp(−u) du, u = Γt, the uniform positive branch thus retains approximately Y_B = 8.70 × 10⁻¹¹ and Y_D = −2.45 × 10⁻¹⁰. These are net yields per entropy and inherit the earlier fit. The dark charge does not determine the total dark matter density.

**What could change the conclusion?** This bound includes dilution, decay and the parent rest-mass force. It excludes arbitrary heating and scattering of the angular field. For example, an additional thermal term ΔV/F² = c_T T²(1−cos θ) removes the negative curvature at peak temperature if c_T exceeds about 2.02 × 10⁻¹⁴. A sufficient survival condition for a single heating peak is c_T < 5.05 × 10⁻¹⁵ with the stated initial energy. Until the energy reaches the barrier, 1−cos θ ≤ 2(1−z). Thus the positive heating work per F² is at most 2(1−z)c_T T_peak², and cooling only lowers the energy. These thresholds are separate tests. The actual thermal coefficient has not been calculated, and a brief positive curvature alone need not erase the sign.

## Reproduction and sources

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. From the extracted directory run

```sh
export OPENBLAS_NUM_THREADS=1
python domains.py > results.txt
python evolve.py > evolution.txt
python lattice.py > lattice.txt
python continuum.py > bounds.txt
python plot.py
```

The archive includes the Step 33 background and Step 43 mass matrices. Survey rows give all seeds, and per-trial CSVs give the fraction of positive sites, coarser sample, endpoint agreement and extreme absolute seeds. Example fields are in examples.npz. The scripts preserve the fitted parameters and test only the indicated model.

- [Boyanovsky et al. on inflationary instabilities](https://arxiv.org/abs/hep-ph/9709232) discuss amplification and backreaction beyond a purely linear treatment.
- [Felder et al. on tachyonic symmetry breaking](https://arxiv.org/abs/hep-th/0106179) discuss nonlinear evolution near an unstable maximum.
- [Azaïs and Wschebor on Rice formulas](https://www.cmat.edu.uy/~wschebor/publications/2004%20azais-mw%20zeros%20of%20random%20polynomial%20systems.pdf) give the general root-counting method.
- [Falkowski, Ruderman and Volansky](https://arxiv.org/abs/1101.4936) give the two-sector asymmetry framework. The potential, timing cases, numerical counts and bounds in this report are this project's calculations.
