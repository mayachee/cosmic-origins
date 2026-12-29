# Cosmic Origins 16 · Can a stationary state supply the missing correlation?

**A correlation can appear conditionally. A preferred arrow of time does not follow.** We replaced Step 15's prescribed field phase with a pair of quantum oscillators in a real stationary state. Grouping the state by the sign of one oscillator's momentum produces equal and opposite field–momentum correlations for the other. In our gravity test one sign can start expansion. Ignoring the sign removes the correlation.

![Second moments and model outcomes](two-readings.png)

Open **pair-lab.html** in a browser to change the sign, geometry and error rate. The first geometry has the largest internal volume in Step 15 at λ = 0.775. These tests concern a specific assumed preparation. A stationary state in ordinary quantum mechanics is a limited model of timelessness. No fundamental theory of time, measurement or quantum gravity is assumed to have been derived.

## 1 · The question behind the test

The earlier pulse required the field Q and its momentum P to fluctuate together in a particular way. We used a positive covariance. The opposite sign gave contraction when integrating in the same coordinate direction. Could a real, stationary wavefunction produce such a covariance without giving the field a complex phase as an input?

Let T be time reversal, ρ a T-invariant state, and O = (QP + PQ)/2. For a spinless oscillator Q is even under T and P is odd. The expectation of a Hermitian operator is real, so antiunitarity implies

    ⟨O⟩ = ⟨T O T⁻¹⟩* = −⟨O⟩,    hence ⟨O⟩ = 0.

The same argument applies after conditioning on a time-reversal-even record of a separate system. If T exchanges two record projectors E₊ and E₋ instead, their probabilities are equal and their conditional means are opposite. This does not require either conditional mean to vanish. The proof assumes the stated symmetry of the state, not just a symmetry of the equations.

There is also a specific obstruction in the model below. An exact eigenstate of C = Nₐ + 2N_b has a reduced field state diagonal in number because each field occupation is paired with an orthogonal partner occupation. Thus ⟨a²⟩ = 0 after tracing out the partner. An interaction that preserves C cannot produce an unconditional ⟨a²⟩ from within one sector.

## 2 · A concrete stationary preparation

Oscillator a represents the field and b is an auxiliary oscillator. Define Nₐ = a†a and N_b = b†b. Fix C = 2M for integer M ≥ 1. Within this finite sector choose the lowest eigenstate of the dimensionless real operator

    H = Nₐ − g (b†a² + b a†²)/(2√M).

The interaction exchanges one partner quantum for two field quanta, preserving C. We used M = 32 and g = 1/3 as examples, then varied both. We make no claim that this cubic operator has a ground state without the sector restriction. The two commuting equations are (C−2M)Ψ = 0 and (H−E₀)Ψ = 0. They require no external time variable to solve. We assume this state is prepared. The calculation does not explain how cooling or a cosmological initial condition would select it.

    |Ψ⟩ = Σⱼ vⱼ |2j⟩ₐ |M−j⟩_b,    0 ≤ j ≤ M.
    Hⱼⱼ = 2j,
    Hⱼ,ⱼ₋₁ = −g √[(M−j+1)(2j)(2j−1)] / (2√M).

For g > 0 the matrix is connected with strictly negative neighboring entries. The lowest eigenvector can be taken strictly positive by the Perron–Frobenius theorem applied to a sufficiently large constant times the identity minus H. Thus the relative coefficients are determined by diagonalization. We do not prescribe a field squeezing angle. The sector, interaction, sign convention, quadrature axes and choice of what to read remain inputs.

## 3 · Read only one bit of the partner

Define Q = a+a† and P = i(a†−a), so [Q,P] = 2i and the vacuum covariance is the identity. A momentum readout on b has two events, positive and negative. The reduced partner state is number diagonal, so both events have probability 1/2 in the ideal measurement model. The field has only even occupation numbers and its first moments vanish.

With real normalized Hermite functions ψₘ, take the momentum representation ⟨p|m⟩ = (−i)ᵐψₘ(p). Write

    Bₘ = 2 ∫₀^∞ ψₘ(p) ψₘ₊₁(p) dp,
    n = Σⱼ 2j vⱼ²,
    c = Σⱼ₌₁ᴹ √[2j(2j−1)] vⱼ vⱼ₋₁ B_(M−j).

The oscillator differential equation gives Bₘ = ψₘ(0)ψ′ₘ₊₁(0) − ψ′ₘ(0)ψₘ₊₁(0). If dₖ = (2k)!/[4ᵏ(k!)²√π], then B₂ₖ = √(4k+2)dₖ and B₂ₖ₊₁ = (2k+1)dₖ/√(k+1). Both are positive. The momentum phase difference between adjacent partner levels gives ⟨a²⟩₊ = ic and ⟨a²⟩₋ = −ic. Therefore the symmetrized field covariances are

    Γ₊ = [[1+2n,  2c], [ 2c, 1+2n]],
    Γ₋ = [[1+2n, −2c], [−2c, 1+2n]],
    Γ_unread = (1+2n) 𝟙.

For the example, n = 0.03019238, c = 0.11147580 and the covariance is ±0.22295160. The conditional determinant is 1.0747084. The states need not be Gaussian. The ellipses in the figure describe their second moments only. Conditioning on the partner's position sign gives real ⟨a²⟩ = ±c and zero field–momentum covariance, a useful control.

**Where the time orientation enters.** The measured momentum sign is itself time-reversal odd. We selected a readout axis and a sign to study each subset. A sign operator on the partner does not commute with its number, so this readout is not by itself a gauge-invariant observable of a closed universe if C is treated as a gauge constraint. A physical reference and record would need to be included in that case. This is an oscillator preparation model. The sign is neither a running clock nor an entropy gradient.

## 4 · How the calculation is connected to gravity

We use Γ−𝟙 as the initial covariance difference in the same homogeneous gravity calculation as Step 15. The auxiliary system and interaction are absent during subsequent evolution. This matching rule is a deliberate approximation. A dynamical handoff, the energy and gravity of the auxiliary system, and formation of classical records have not been modeled. The conditional and unconditional simulations are alternative mean-source prescriptions. Averaging two nonlinear geometries is not equivalent to evolving their averaged source. No control of gravity by a remote measurement is implied.

The 118 reference geometries in catalogue.csv come from Step 15. With magnetic flux integers nᵢ, aᵢ = (nᵢ/3)², xᵢ = Rᵢ⁻², W = Σ aᵢxᵢ² and λ = 0.775 they solve K = xᵢ−2aᵢxᵢ² and 4K+W = λ. Rank orders 1/∏xᵢ from largest to smallest. It carries no probabilities.

The unperturbed circle has radius A = cosh(κt)/κ for κ = √K. The four spheres are initially static. Define H_A = d ln A/dt, hᵢ = d ln Rᵢ/dt, Θ = H_A + 2Σhᵢ. Let u = (f,q)ᵀ be scalar solutions satisfying ü + Θu̇ + m²u = 0 with m² = 0.009137131379117905. At the start u = (1/√(2D),0) and u̇ = (0,κ√(D/2)), where D is the logarithmic derivative at the equator of the regular Euclidean scalar solution in field.py. Put Δ = Γ−𝟙 and η = 0.0001.

    ρ = η(u̇ᵀΔu̇ + m²uᵀΔu)/2,     p = η(u̇ᵀΔu̇ − m²uᵀΔu)/2,
    L = (λ−W)/4 + (ρ−p)/8,
    Ḣ_A = L−ΘH_A,    ḣᵢ = L+2aᵢxᵢ²−xᵢ−Θhᵢ,
    (Θ²−H_A²−2Σhᵢ²)/2 + Σxᵢ−W = λ+ρ.

A common rescaling of x at rest restores the last equation before integration. This source is a conserved difference of two mode stresses. The calculation omits the changing vacuum polarization and all spatially varying modes.

The identity d[(Σhᵢ)/A]/dt = −[Σhᵢ²+(ρ+p)/2]/A explains why negative weighted stress matters for growth from rest. When the partner is ignored, Δ = 2n𝟙, hence ρ+p = 2ηn |u̇|² ≥ 0. **The unconditional source cannot start sustained growth of the sphere product from rest in this model.** The stronger observation of rapid contraction in every tested unread run is numerical.

| Readout | 3 growing | 5 growing | 7 growing | 9 growing | Rapid contraction |
|---|---:|---:|---:|---:|---:|
| Positive momentum | 26 | 31 | 40 | 21 | 0 |
| Negative momentum | 0 | 0 | 0 | 0 | 118 |
| Ignored | 0 | 0 | 0 | 0 | 118 |

Each row uses the same 118 inputs. A growing circle adds one direction and each growing sphere adds two. We stop at Θ = −2 or t = 700. Rapid contraction refers to the total volume. It does not imply that all directions contract or that a singularity follows. For growth we require H_A > 10⁻⁵ and a fixed point residual below 10⁻⁶ including all rates, curvatures, ρ and p as specified in gravity.py. The counts give no probability for the real universe. The two opposite conditional evolutions also map to each other under reversal of the coordinate time and field momentum with initial geometric rates zero.

## 5 · An error threshold and a fluctuation warning

On the fixed reference geometry write T = κt and define

    I = ∫₀^∞ f′² sech(T) dT,  J = ∫₀^∞ q′² sech(T) dT,
    K_cross = ∫₀^∞ f′q′ sech(T) dT.
    S = I Δ₁₁ + J Δ₂₂ + 2 K_cross Δ₁₂.

Here primes refer to T. The numerical integrals run to T = 36. S is the normalized integral of the field change in ρ+p on a fixed background. Its sign indicates the leading effect. Only the coupled calculation checks the subsequent geometry.

For rank 1, I ≈ J ≈ 0.2046742 and K_cross ≈ −0.0929230. With independent symmetric sign errors at rate e, a reported positive record has conditional covariance (1−e)Γ₊ + eΓ₋. The off-diagonal term is multiplied by 1−2e. The fixed-background sign flips at

    e* = [1 + n(I+J)/(2c K_cross)]/2 ≈ 0.201718.

In the responding calculation, 20.1% errors still gave three growing dimensions and 20.2% reached rapid contraction. This agreement is a model check. It is not a universal precision requirement. The fixed-background estimates range from 6.62% to 28.26% over the 118 starts.

For an independent check tests.py integrates the Hermite wavefunctions in momentum space to form the conditional density matrix. For the single-mode observable

    Ŝ = I Q² + J P² + K_cross(QP+PQ) − (I+J)𝟙,

the exact conditional second moment at rank 1 is computed using two extra occupation levels to represent the action of a quadratic observable. This avoids assuming Gaussian statistics.

| Positive momentum, rank 1 | Value |
|---|---:|
| Mean of Ŝ | −0.01671625 |
| Standard deviation | 0.20860333 |
| Standard deviation divided by absolute mean | 12.48 |

The spread is intrinsic to the state. It is not an error bar on the numerical integration. It warns that a single average need not describe a typical realization. Establishing how gravity responds would require a theory of stress fluctuations and the records, beyond this mean-source calculation. For comparison the negative reading has mean +0.06615306, and the unread state has mean +0.02471841.

## 6 · Checks and reproducibility

Install NumPy, SciPy, mpmath and Matplotlib for Python 3. Run in the extracted folder. The optional interface test uses Node.js. The simulations use up to five processes.

    python pair.py
    python gravity.py
    python tests.py
    python plot.py
    node check.js

- states.csv contains 70 sector and coupling settings. The maximum eigenvector residual was below 1.5 × 10⁻¹⁴. Four small sectors were also verified using independent two-oscillator creation and annihilation matrices.
- direct.csv checks six density matrices by quadrature. The covariance errors were below 5 × 10⁻¹⁵ in this run.
- gravity.csv contains 354 runs. The maximum sampled constraint residual was below 7.2 × 10⁻¹⁰.
- thresholds.csv records 118 integral calculations. tests.csv contains 30 RK45 checks including position-sign controls, 14 error rates and 60 combinations of M and g for the leading geometry. At g = 0.9 every tested M contracted even with a positive reading. The sign of S matched the growth versus contraction classifications in all 104 additional tests.
- The offline lab reads precomputed values. check.js checks 368 interface cases with a mock document.

## Context

[Relational Dynamics with Periodic Clocks](https://arxiv.org/abs/2409.06479) explains the care required to turn conditional descriptions into observables in constrained quantum systems. [Long-time dynamics of spontaneous parametric down-conversion and quantum limitations of conversion efficiency](https://arxiv.org/abs/quant-ph/9809089) provides background on a quantized pump and pair production. These sources motivate ingredients. They do not establish this cosmological preparation. No experimental confirmation or priority is claimed.

**Open problem.** Can a closed model produce physical records of the relative sign, include their gravitational effect and suppress fluctuations sufficiently for a classical history to emerge? Even such a model would still have to explain entropy growth to address the thermodynamic arrow of time.
