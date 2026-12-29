# Cosmic Origins 47 · Can a temporary preference survive its own reversal?

**Yes in this model.** After a short push toward the matter-favoring well, the field retains both a displacement and a velocity. Turning off the push when the field becomes unstable gave the original sign everywhere on 4,080 of 4,096 grids. Even reversing the force at the same instant left 3,586 grids with that sign throughout. The duration of the push is crucial. The result assumes a preferred direction during the early stage. It cannot explain where that direction comes from.

![Four force histories on the same starting regions](early-push.png)

## 1 · The controlled comparison

Imagine a ball in a shallow bowl. A weak force starts it moving to the right. The bowl changes shape until the middle becomes a hill between two valleys. The ball can roll into the right valley even if a weak force now pushes left. In the equations the relevant quantity is the component of the motion that grows after the change.

The starting regions use the same initial Gaussian draws across the four schedules at each duration. Each sphere contains 2,109 sampled points and has the reference observable size from Step 37. All reported spatial counts refer to the sign of the growing field. The matter label follows Step 43's fitted decay convention. These are simulated regions, not observed universes. An e-fold multiplies all distances by e. Half an e-fold increases distances by about 65%.

| Force before the transition | Force afterward | All matter-favoring | All antimatter-favoring | Mixed |
|---|---|---:|---:|---:|
| Off | Positive | 3,331 | 120 | 645 |
| Positive | Off | 4,080 | 2 | 14 |
| Positive | Negative | 3,586 | 67 | 443 |
| Positive | Positive | 4,096 | 0 | 0 |

All rows use half an e-fold of stable evolution. Turning a **negative** push off instead produced 4,074 all-negative regions, zero all-positive regions and 22 mixed ones. The finite sample is not perfectly mirrored. The probability law is exactly symmetric if all signed inputs are reversed. A zero count does not mean zero physical probability.

## 2 · The rotation symmetry test

Keep Step 46's two heavy real scalars B = (Bₛ,B_c), unit vector n = (sin θ,cos θ), CP direction eₛ = (1,0) and canonical scalar S = Fθ. Energies are in GeV. Use M = 10¹², p = 0.01, |q| = 0.01, I = 4.64472 × 10⁻²⁸, F = 4.78322 × 10¹⁶. I is the polynomial quark CP invariant used earlier. The proposed dependence on I is an assumption. The Standard Model does not specify p or q.

    V = V₀(θ) + M² |B|²/2 − M³ B·(p n + q I eₛ)
    V₀/F² = κ (cos θ − z)²
    z = cos(24.6381°),   κ = (5.60207)² cos(45°)/z.

At qI = 0 with V₀ constant, rotating B and shifting θ together leaves the action invariant. The kinetic terms respect the same transformation. A symmetry-preserving calculation cannot generate an angular potential from these terms alone. V₀ and the fixed vector q I eₛ break that symmetry in the full problem.

**Exact restricted result.** With θ held fixed, the two B fields are Gaussian. Completing the square gives B_min = M(p n + q I eₛ). The determinant of their quadratic fluctuation operator is independent of θ. For constant backgrounds the result of integrating them out is therefore

    V_eff = V₀ − p q I M⁴ sin θ − M⁴(p² + q² I²)/2.

This cancellation holds for the stated Gaussian sector beyond simply minimizing the classical potential. For varying θ the result also contains derivative terms. Following the moving minimum changes the kinetic coefficient by η = (pM/F)² = 4.37 × 10⁻¹⁴ at leading order. The switches used here represent changes slow on the heavy timescale 1/M but potentially fast on the expansion timescale 1/H.

A useful check is to translate Bₛ by M q I for constant q. The CP-odd cross term becomes the explicit angular tilt above. The pair transfers the assumed sign into the potential. It does not predict that sign. A changing q also produces derivative terms from this translation. The calculations take the slow-heavy-field limit and prescribe q externally.

## 3 · Quantum corrections when the angle also fluctuates

At the heavy minimum use canonical coordinates ordered as S, the heavy direction tangent to n, and the radial direction n. Let c = V_eff''(S) and take the angular potential inherited from Step 43 as an input. The Hessian has a radial eigenvalue M² and a two-by-two block

```math
\begin{pmatrix}
c+\eta M^2 & -\sqrt{\eta} M^2 \\
-\sqrt{\eta} M^2 & M^2
\end{pmatrix}.
```

Its trace is M²(1+η)+c and its determinant is M² c. The apparently large η M² cancels in the static light curvature. The heavy eigenvalue depends only weakly on the soft curvature c. The code checks this against the Cartesian Hessian at four angles with high-precision arithmetic.

Use the flat-space scalar one-loop contribution x²[ln(x/μ²)−3/2]/(64π²) for each positive heavy mass squared x. At μ = M the absolute heavy correction to the hill curvature is about 2.05 × 10⁻²⁴ of its magnitude in this subtraction scheme. The change in the tilt slope at the origin is about 6.05 × 10⁻²⁶ of the original slope. Scales M/2 and 2M are also tested. These are heavy-eigenvalue contributions in a specified model. They are not physical all-orders bounds. The unstable light mode, extra interactions, curved-space corrections, independent symmetry-breaking counterterms and the ultraviolet origin of the source have not been matched. The Step 43 fermion potential is already included in V₀.

**Two vulnerabilities remain.** A fractional bare squared-mass splitting near 1.02 × 10⁻¹⁰ competes with the assumed instability. Also, the angle-independent vacuum term is about 11.46 million times the inflationary energy density. We assume its subtraction and that the pair was already tracking its minimum. Starting both heavy fields at zero would invalidate the background. If the entire energy budget were available, the initial fractional displacement from that minimum could be at most 2.95 × 10⁻⁴. These issues require independent physics.

## 4 · Derive the timing effect

Hold the total duration at 46.5583 e-folds with H = 0.495158 GeV. Use the flat constant-H approximation of Step 44. Over the first L e-folds choose a stable scalar mass equal to H, zero homogeneous mean and zero mean velocity at the beginning. Then change the mass squared at the origin to −μ² with μ = 2.1084 GeV. The preparation and change in stability are assumptions.

Write f = p |q| I M⁴/F and use primes for e-fold derivatives. With the early positive force the mean obeys

    S″ + 3S′ + S = f/H².

For stable exponents a,b = (−3 ± √5)/2 the displacement at the transition is

    S₀ = (f/H²) [1 + (b exp(aL) − a exp(bL))/(a−b)].

Its derivative gives v₀. After the instability the linearized equation is S″+3S′−(μ/H)² S = s f/H², where the late sign s is +1, 0 or −1. The solution has growth exponent α = 3.01451 and decay exponent −β = −6.01451. The coefficient of the growing exponential is

    G = [β S₀ + v₀ + s f/(α H²)] / (α+β).

Thus the later push must overcome both the earlier displacement and the earlier velocity. With equal and opposite forces, G crosses zero at L = 0.256509 e-folds. This is the cancellation point of the homogeneous growing coefficient. A random region still has fluctuations there. It is not a universal constant. With a fixed nonzero force the common amplitude cancels out of this timing equation, while the probability of a uniform grid still depends strongly on the amplitude.

For L = 0.5 the early positional and velocity contributions are 1.969 and 1.032 in units of the seed standard deviation. Their sum is 3.001. The later force contributes ±1.377. Even the negative sign leaves a positive mean of 1.624. An early pulse alone gave 4,080 positive grids. Keeping only its position would give 3,812, and keeping only its velocity would give 2,916. These last two cases are artificial diagnostics on the same fluctuations.

## 5 · Spatial tests and smooth transitions

Step 44's Gaussian finite-time mode state is now evolved through the stable stage as well as the unstable stage. For K the physical wave number divided by H at the transition, the stable initial wave number is K exp L. The Bessel index is √1.25 before the switch and √(2.25+μ²/H²) afterward. Match both the mode and its derivative. The default transition band is exp(−L) ≤ K ≤ 256. The comparison band in fixed.csv instead uses 1 ≤ K ≤ 256. The radius in Hubble units at the transition grows as exp(L−2.29216).

Form the isotropic covariance by integrating the growing power times sin(Kr)/(Kr) over d ln K and sample it by Cholesky decomposition. A 10⁻¹² diagonal addition stabilizes the normalized covariance. Rows in grids.csv and pulse.csv with the same L use identical draws. The angles in the roll tests come from separate homogeneous calculations. There is no full nonlinear three-dimensional simulation for these schedules.

For the smooth, continuous Gaussian seed, onset.py also evaluates the Step 45 Kac–Rice bound between sites. Normalize the fluctuations to unit variance, let b be the positive shift, r the radius and s² = ⟨K²⟩/3, h = ⟨K⁴⟩/5. The probability of a nonpositive point anywhere in the ball is bounded by the failure probability at its center plus half the expected number of candidate extrema of the zero surface. An interior candidate is a zero where two transverse derivatives vanish. A boundary candidate is a zero where the azimuthal derivative vanishes. A mixed ball has at least two extrema almost surely. The code bounds the conditional Jacobians by Cauchy–Schwarz and the triangle inequality and integrates the boundary term over polar angle.

With the half-e-fold pulse, the numerical upper bound on failure is 0.00874. The corresponding lower bound for an all-positive continuous growing seed is approximately 99.13%. It applies to the chosen spectrum and evolution, not all scales or subsequent plasma dynamics.

Independent direct mode integrations agree with the Bessel projection to better than 10⁻⁶ on the tested modes. The nonlinear local tests include 415 pulse trajectories and 104 persistent-force trajectories. A half-cosine ramp simultaneously changes the mass and the force over 0.05, 0.25 and 0.5 e-folds. The mean remains positive for both switch-off and reversal. For the 0.25 e-fold reversal ramp the mean divided by the seed standard deviation is 2.44. These checks vary the transition duration. They do not derive it from a microscopic source.

## 6 · A physical complication after inflation

Suppose a constant tilt survives after inflation. With zero tilt the wall through θ = 0 between opposite wells has tension

    σ_wall = 2 F² √(2κ) [sin θᵥ − θᵥ cos θᵥ] = 8.32 × 10³² GeV³.

The persistent tilt splits the vacuum energies by 2 p |q| I M⁴ sin θᵥ ≈ 3.87 × 10¹⁶ GeV⁴. This is less than 10⁻¹⁶ of the barrier. A conventional radiation-era scaling-network estimate with unit coefficients would require about 1.56 × 10²⁹ GeV⁴ for annihilation before wall domination. That estimate assumes a horizon-scale network. It cannot directly describe inflation-stretched regions.

For a separate causal check, assume the lower vacuum energy is set to zero and a homogeneous higher-energy interior stays there. In the Step 33 radiation background the excess vacuum energy would match radiation at about 5,736 GeV. The local Hubble rate is bounded below by H_v = √[ΔV/(3M_Pl²)]. From the end of inflation the furthest possible future light travel in comoving units is then at most 1/H_v with a_end = 1. This is less than 6.4 × 10⁻¹⁰ of the reference sphere's radius. Integrating the specified expansion gives about 1.33 × 10⁻¹⁵. A distant boundary cannot be assumed to sweep away a large false region in this approximation. This is not a simulation of a gravitating wall or tunneling.

If the tilt switches off, that particular vacuum energy difference goes away. Walls can still persist between equal-energy regions. The pulse can reduce the initial chance of a mixed region, but neither reheating stability nor realistic domain evolution has been demonstrated.

## Reproduce

Use Python 3 with NumPy 2+, SciPy, mpmath and Matplotlib. Run inside the extracted directory. onset.py writes the paired sample data needed for memory.py and figure.py.

```sh
export OPENBLAS_NUM_THREADS=1
python protection.py > protection.txt
python onset.py > onset.txt
python memory.py > memory.txt
python verify.py > checks.txt
python gradual.py > gradual.txt
python walls.py > walls.txt
python figure.py
```

The Step 46 quark-input calculation and its original extrema files are included for comparison. Reproduction uses the default floating-point libraries, so near-zero signs can be sensitive to the platform.

## Background reading

- [Scalar one-loop effective potential](https://arxiv.org/pdf/1902.04470#page=6) gives the conventions for the scalar contribution used in the heavy-mode calculation.
- [Azaïs and Wschebor, Theorem 1](https://www.cmat.edu.uy/~wschebor/publications/2004%20azais-mw%20zeros%20of%20random%20polynomial%20systems.pdf) gives the underlying counting formula.
- [Saikawa on domain walls](https://arxiv.org/abs/1703.02576) provides the scaling-network diagnostic. [Inflationary correlations and wall stability](https://arxiv.org/abs/2211.06849) discusses why a population imbalance does not guarantee rapid wall removal.
- [Quark input data, Table 2](https://arxiv.org/pdf/2510.01312#page=14) supplies the common-scale inputs from Step 46. The interactions, timing results and numerical counts here are model tests for this project.
