# Cosmic Origins · Step 48
## Can contraction give a field a preference for matter?

Contraction can strengthen an existing motion. An early force can also leave a displacement that survives the bounce. For the symmetric dynamics tested here, every possible history with a preference for matter has an equally probable mirror history with a preference for antimatter when the initial ensemble is symmetric and the source vanishes.

The labels “matter” and “antimatter” assume the sign convention and decay mechanism of the earlier project. This exercise follows the field up to branch selection. It does not calculate the observed baryon abundance or establish that our universe bounced.

![Two separate test-field calculations](bounce-memory.png)

## 1. What symmetry rules out

Take a canonical test field S with an even potential V(S,t) on a prescribed expanding or contracting background. Its homogeneous equation is

$$
\ddot S+3(\dot a/a)\dot S+\partial_S V=f(t).
$$

Changing the signs of S, its velocity and the source f preserves this equation. For zero source, uniqueness pairs each solution with its negative on the very same background. With equal initial probabilities for both signs, any sign-odd outcome has zero mean. In particular, perfectly vanishing classical data give the zero solution, even when it becomes unstable. A fluctuating state can still pick a sign locally. An imposed source with a chosen sign breaks the pairing.

## 2. How a field can come to rest away from zero

For a free homogeneous spectator, define momentum per comoving volume as P = a³ dS/dt. Then dP/dt = a³ f. With f = 0 the velocity scales as a⁻³ and preserves its sign. At equal scale factors before and after a bounce the velocities match.

Now let a(t) be positive and even. Start at rest at −T, apply a constant positive source until zero and its negative until T. The integrals of a³ f cancel, so P(T) = 0. But P is positive throughout the open interval, hence

$$
S(T)-S(-T)=\int_{-T}^T P(t)a(t)^{-3}\,dt>0.
$$

Reversing both pushes reverses this displacement. The mechanism also works in static space. No preferred sign follows from the bounce.

For the top chart, take the effective flat bounce from [the project time notes](https://github.com/mayachee/cosmic-origins/blob/main/time.md), with a separate spectator and negligible backreaction. In units u = t/t_B the scale factor is a/a_B = (1+u²)^(1/6). Between u = −10 and +10 a free initial speed grows by √101 at the bounce and returns to its original value. With zero initial motion and source +1 then −1 in rescaled units, the final displacement is 255.81235 field units and the residual derivative is below 10⁻¹². Both curves use their own peak for display. These units are independent of the GeV calculation below.

## 3. Closed universe and a field with two possible outcomes

Extend the Step 33 vacuum stage backwards as closed de Sitter space. Write x = Ht, with primes denoting d/dx. Here H = 0.49515793 GeV is a constant vacuum scale, a = cosh(x)/H, and the actual expansion rate is H tanh(x). It vanishes at the bounce. We choose the initial time −X and release time +X, where X = acosh(H a_i exp(0.5)) = 1.09081846 using the Step 33 scale factor a_i. The contraction lasts 0.50460 e-folds. This is an assumed background, independent of the flat bounce above.

Until release the equation is

$$
S''+3\tanh x\,S'+(m/H)^2 S=D(x).
$$

We prescribe a uniform source D = f/H² of magnitude 3.96052 GeV during either half or a stated fraction of it. The Step 47 illustration uses f = p q I M⁴/F with p = q = 0.01, I = 4.6447233 × 10⁻²⁸, M = 10¹² GeV and F = 4.7832159 × 10¹⁶ GeV. The coupling, sign and timing are assumptions. A quark-sector CP invariant alone does not derive this interaction.

### An exact timing check

Set m/H = √2 and start from zero field and velocity. Let η = arctan(sinh x), b = η(X) and Y = S sec η. Substitution gives

$$
Y_{\eta\eta}+Y=D\sec^3\eta.
$$

For a constant D over the chosen half interval, integrate D sin(b−η) sec³η over that interval and multiply by cos b to obtain S at release. The two antiderivatives needed are tan η and tan²η/2. Thus

$$
S_{\rm early}=\tfrac32 D\sin^2 b,\qquad
S_{\rm late}=\tfrac12 D\sin^2 b.
$$

The early displacement is exactly **three times** the late one for every X > 0 at this mass. For our parameters these are 3.77531 and 1.25844 GeV. The ratio applies to displacement only. Their derivatives have opposite signs, and their growing amplitudes are 2.38464 and 1.06474 GeV. The same displacement ratio can occur for constant acceleration in static space, so it cannot diagnose a bounce.

### Which side wins?

At release the source turns off. Write S = Fθ and use V/F² = κ(cos θ − z)², z = cos(24.6381079°), κ = (5.60207 GeV)² cos(π/4)/z. The growing solution near θ = 0 has asymptotic rate α = √(9/4 + 2κ(1−z)/H²) − 3/2. Define G by extrapolating the linear solution,

$$
G=\lim_{x\to\infty}e^{-\alpha(x-X)}S_{\rm linear}(x)
\simeq 0.728833 S(X)+0.128211 S'(X).
$$

G measures a signed growing field amplitude in GeV. Its sign predicts the branch in the homogeneous nonlinear examples checked here. It is not a particle count. The linear projection runs to X + 11, with a longer convergence test. The nonlinear calculation evolves the full angular potential separately.

| Initial mean and source | m/H | G (GeV) | Final angle |
|---|---:|---:|---:|
| Zero, no source | 1 | 0 | 0° unstable |
| S = 0, S′ = +0.10 GeV, no source | 1 | +0.24046 | +24.638° |
| S = 0, S′ = −0.10 GeV, no source | 1 | −0.24046 | −24.638° |
| Zero, positive early push | 1 | +4.49406 | +24.638° |
| Zero, positive late push | 1 | +1.19139 | +24.638° |
| Zero, positive early push | 3 | −0.40522 | −24.638° |

With m/H = 1, the early push gives 3.77 times the growing amplitude of the late push. It leaves S = 6.41036 GeV and a **negative** physical velocity H S′ = −0.68753 GeV² at release. The positive position term wins. For comparison, replacing the signed damping by its absolute value or switching it off during the stable period gives ratios 1.33 and 1.47. Earlier forcing also allows more travel time.

The mass changes the phase of the field's oscillation before release. For the same positive early force, the linear response crosses zero near m/H = 2.0691, 3.5093 and 4.9391 in the scanned interval. Smoothing the switch over H Δt = 0.05, 0.25 and 0.50 preserves the signs at 1 and 3. The result at 2 reverses for the widest transition. The crossing locations depend on the assumed history.

## 4. How often does a whole sampled region agree?

The reference run uses 8,192 realizations of a Gaussian field and 2,109 points per realization. Each row reuses the same fluctuations with a different uniform shift. “All” means all sampled sites in one region.

| Source at m/H = 1 | All positive | All negative | Mixed |
|---|---:|---:|---:|
| None | 2,981 | 2,936 | 2,275 |
| 5% of reference before bounce | 7,348 | 203 | 641 |
| 5% of reference after bounce | 4,339 | 1,752 | 2,101 |

The zero-source excess of 45 is 0.59 Monte Carlo standard errors from zero. The exact sign argument is stronger than this sampling check. A uniform sign occurs in 72.23% of the reference realizations and 73.69% on a coarser subset of 257 sites. Smaller patches between sampled sites could be missed. The probabilities depend on our state, region and mode model.

For reproducibility, use scalar harmonics n = 1 through 128 on the unit three-sphere, including the homogeneous n = 1. Add (n²−1) sech²x to the dimensionless mass squared in the linear equation. At the initial time x_i choose W² = (m/H)² + (n²−1) sech²x_i and u = H/√(2 cosh³(x_i) W), u′ = −iWu. A second state adds −tanh(x_i)u to u′. These are finite-band choices. The initial state on the contracting side and the later switch already specify a temporal ordering.

Project each mode onto its growing coefficient G_n. At angular separation d the covariance is

$$
C(d)=\sum_n \frac{n^2|G_n|^2}{2\pi^2}\frac{\sin(nd)}{n\sin d}.
$$

The angular radius 0.100584 follows the earlier reference scale exp(−2.2921564)/(H a_i). The simulation maps a ball of grid points to the sphere, rounds embedding dot products to 14 decimals and adds 10⁻¹⁰ to the normalized covariance diagonal for Cholesky sampling. The reference standard deviation is 0.144842 GeV, with 40.92% of the variance from the homogeneous mode. Raising the cutoff to 256 while extending the projection and tightening the solver changes the standard deviation by less than 2 × 10⁻⁹ in relative terms for the three checked masses. This tests numerical precision within the chosen model.

## 5. What is still missing?

The decisive missing input is a microscopic interaction that predicts the sign, size and time dependence of the source along with the mass history. A viable theory would also have to evolve spatial gradients through nonlinear growth, include energy exchange and backreaction, and compute particle production and washout. None of these tests establishes a stable scalar-tensor bounce, a quantum origin of time, or a common origin for dark matter and baryons.

## Reproduce the run

Use Python 3 with NumPy, SciPy and Matplotlib. The recorded run used versions 2.3.5, 1.17.0 and 3.10.8 respectively. Run from the extracted directory. The scripts overwrite the bundled outputs.

```bash
export OPENBLAS_NUM_THREADS=1
python bounce.py > results.txt
python dynamics.py > dynamics.txt
python spatial.py > spatial.txt
python verify.py > checks.txt
python figure.py
```

The inherited modules domains.py and reheating.py supply parameters and grid functions. The main tables are scan.csv, mass-scan.csv, kernel.csv and grids.csv. The case CSVs contain standardized realization statistics. examples.npz contains three illustrative fields chosen by sign pattern. The verification log covers exact solutions, reversibility, conserved mode normalization, cutoff sensitivity and grid checks. The analytical response calculation also checks the forward integration in dynamics.py.

## Background reading

- [Ashtekar, Pawłowski and Singh, quantum cosmology with a massless scalar](https://arxiv.org/abs/gr-qc/0604013)
- [Taujanskas, global de Sitter geometry and conformal coordinates](https://arxiv.org/abs/1809.01559)
- [Propagators and Gaussian effective actions in various patches of de Sitter space](https://doi.org/10.1103/PhysRevD.100.105011)

These references provide mathematical background. The force schedule, parameter tests and numerical counts here are project calculations.
