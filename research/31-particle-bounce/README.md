# Cosmic Origins 31 · A common source for two particle excesses

**One rolling scalar can support a smooth closed bounce and, through an assumed interaction, generate equal net excesses in two quantum fields.** The exact equality follows from a conserved charge. The size and sign of the excess depend on how the coupling changes. This model does not identify the fields with baryons or dark matter.

![Changing the phase reverses the sign of the excess](shared-production.png)

Open **particle-lab.html** offline. Try **Fixed phase**, **Forward phase** and **Reverse phase**. Then choose gravity alone. The mean counts are over repeated preparations of a whole compact model universe, summed over the retained harmonics. They are not counts per cubic meter or probabilities for our universe.

## 1 · The test and the verdict

Step 30 prescribed a transfer of vacuum energy to matter and radiation. Its simplest fluid implementation had a negative squared sound speed. Here we change the background to obtain a tractable particle-production problem, use a canonical scalar as the source and calculate the evolution of two quantum fields on it. We do not implement Step 30's prescribed abundance curves. A classical background and two quantum fields are an approximation to a coupled problem.

| Question | Result in this calculation |
| --- | --- |
| Smooth transition from contraction to expansion | Exact for the chosen background with positive spatial curvature |
| Production of massive particles | Yes, including weak pair production from gravity alone |
| More particles than antiparticles | Yes in a selected rolling branch with a changing complex phase |
| Explanation of why that sign was selected | Open. The opposite roll produces the opposite sign |
| One source for both excesses | Yes. An exact symmetry locks the two net numbers together |
| Thermal entropy and a universal time direction | Open. The full test-field state stays pure |
| A fit to observed baryons, dark matter and curvature | Fails. The fields are hypothetical and the expansion history is unrealistic |

## 2 · A bounce supported by a scalar

Use a closed unit three-sphere with physical radius a, dimensionless conformal time η, cosmic time dt = a dη, reduced Planck mass M and natural units. Primes denote conformal derivatives. Set

    a(η) = a_b √(1+s²η²),       0 < s < 1,       a_b M = 1000,       s = 1/2
    h = a′/a = s²η/(1+s²η²),    H = h/a.

The radius is positive and H changes from negative to positive with cosmic derivative s²/a_b² at the minimum. The closed Friedmann equations require the following scalar kinetic energy and potential.

    φ′²/(2M²) = 1 + h² − h′
    a² U(φ)/M² = 2 + 2h² + h′.

The first right-hand side is [1−s² + 2s²(1+s²)η² + s⁴η⁴]/(1+s²η²)² > 0. Choose φ(0)=0 and φ′>0. The function is strictly monotone, so its inverse η_*(φ) exists. This defines a single-valued potential along the solution. Conservation gives the scalar equation of motion. The curvature and scalar potential support the bounce together. A flat universe with a canonical scalar alone would obey dH/dt ≤ 0. The canonical scalar has a positive kinetic term and unit local propagation speed. We have not proved stability of the full coupled perturbation system.

## 3 · A single interaction linking two otherwise distinct families

Let V and D be complex, conformally coupled spectator scalars with constant physical masses μ_V/a_b and μ_D/a_b, where μ_V = 1 and μ_D = 2. V is a possible precursor for a visible sector and D is a possible dark-sector carrier. No Standard Model conversion or dark matter stability is assumed to have been demonstrated.

Add a real interaction potential B(φ) V*D* + B*(φ) VD, with the chosen function

    B(φ) = g exp[−η_*²/(2τ²) − iΩη_*] / a(η_*)²,     τ = 0.8.

Here both a(η_*) and η_* are fixed functions of φ from the reconstruction. This defines a local scalar-dependent coupling. Its shape and phase are design choices, not a consequence of gravity. Along the selected solution the conformal coupling is G(η) = a² B = g exp[−η²/(2τ²) − iΩη]. The potential U is even in φ. Reversing the scalar roll from the same central value leaves the geometry unchanged and conjugates G. If both rolls are weighted equally the ensemble excess cancels. The incoming vacuum also specifies a time boundary condition.

The interaction is invariant under V → exp(iθ)V and D → exp(−iθ)D. It breaks the two separate number symmetries but preserves Q_V − Q_D. Each Q is particles minus antiparticles in that family. Starting in a neutral vacuum gives the exact selection rule

    Q_V − Q_D = 0,     hence Q_V = Q_D.

This holds for every joint charge measurement at late times, not only for the means. The conserved combination is zero even when both individual excesses are positive. We assigned opposite charges under that symmetry. This is not a derivation of Standard Model baryon number. A constant complex phase can be removed by a constant field redefinition. A time-dependent redefinition introduces derivative couplings. The changing phase supplies a physical bias.

## 4 · Why the sign can change

On the unit three-sphere the scalar Laplacian has eigenvalues −(n²−1) with degeneracy n², n ≥ 1. Use a real harmonic basis. With conformal coupling, the rescaled column Y = a(V,D*) for each mode obeys

    Y″ + W² Y = 0
    W² = [ n²+μ_V²(1+s²η²)       G                 ]
         [ G*                    n²+μ_D²(1+s²η²)   ].

The physical mass matrix is positive for |g| < μ_V μ_D = 2, since its diagonal product is smallest at the bounce and |G| is largest there. The scan stops at g = 1.5. The principal gradient terms are positive. This test does not rule out every instability or verify a quantum completion.

An analytic check removes expansion by setting s = 0 and takes g small. With w_i = √(n²+μ_i²) and W = w_V+w_D, the first-order amplitude for creating a V,D pair is proportional to the Fourier integral of G exp(iWη)/(2√(w_V w_D)). For the antiparticle pair use G*. Evaluating the Gaussian gives the mean charge per harmonic to leading order.

    ⟨Q_V⟩ = ⟨Q_D⟩
      = π g² τ²/(2 w_V w_D) ×
        {exp[−τ²(W−Ω)²] − exp[−τ²(W+Ω)²]} + O(g⁴).

This is positive for Ω > 0, negative for Ω < 0 and zero at Ω = 0 to this order. The fixed-phase zero also follows exactly from conjugation symmetry. The static test isolates the interaction. The full bouncing example is solved numerically without expanding in g.

For g = 0 each family satisfies a Weber equation. The exact incoming-to-outgoing occupation per particle species and per harmonic is exp[−π(n²+μ_i²)/(s μ_i)]. Antiparticles have the same mean. The bounce creates balanced pairs in this limit. The standard Weber result applies here because the mode equation is identical after replacing continuous momentum by the discrete index n.

## 5 · Counts, probabilities and independent checks

We integrate positive and negative frequency solutions from η = −10 to +10 for n = 1,…,16. In the free tails use an adiabatic endpoint basis with W₂ = w − w″/(4w²) + 3w′²/(8w³), normalized by 1/√(2W₂) with its amplitude derivative. The incoming vacuum is defined by this basis. At finite times the definition of particles depends on the choice of basis. Varying the endpoints and mode cutoff tests the late-time limit.

The operator vector is ordered (a_V,b_D,b_V†,a_D†), with a for particles and b for antiparticles. Write its transfer matrix in two-by-two blocks A,B,C,Dₘ. It preserves J = diag(1,1,−1,−1). The diagonals of BB† give V particles and D antiparticles. Those of CC† give V antiparticles and D particles. Weight by n² and sum.

| g | Ω | V | anti-V | D | anti-D | Net per family |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | any | 3.49 × 10⁻⁶ | 3.49 × 10⁻⁶ | 1.51 × 10⁻⁷ | 1.51 × 10⁻⁷ | 0 |
| 1 | 0 | 0.002892 | 0.002892 | 0.000851 | 0.000851 | 0 |
| 1 | +4 | 0.614163 | 0.000354 | 0.613813 | 0.000003 | +0.613809 |
| 1 | −4 | 0.000354 | 0.614163 | 0.000003 | 0.613813 | −0.613809 |

**Mean versus one outcome.** The incoming vacuum expressed in outgoing operators is a two-sided squeezed state. Its pair matrix is Z = (A†)⁻¹ C†. Its positive-charge creation modes are V and anti-D, and the opposite modes are anti-V and D. For the V net count, multiplying a V creation operator by z and an anti-V creation operator by z⁻¹ changes Z₁₂ by z and Z₂₁ by z⁻¹. Diagonal entries are unchanged. The overlap of normalized Gaussian pair states gives the generating function for one harmonic,

    P_n(z) = d / [d + |Z₁₂|²(1−z) + |Z₂₁|²(1−z⁻¹)],
    d = det(I − ZZ†).

One way to see the determinant is to expand the pair-state overlap in boson contractions. The logarithm sums closed contraction cycles as Σ tr[(Z† Z_modified)^j]/j = −log det(I−Z† Z_modified). Normalizing at z = 1 gives the formula. The full generating function is the product of P_n(z) raised to n². The vacuum survival probability is the product of d raised to n². It is also the product of det(I+BB†) raised to −n².

For g = 1, Ω = 4 the probability of a positive excess is about 43.0544%, zero excess about 56.9456%, and a negative excess below 0.0001%. The probability that no particles are present at all is about 56.9299%. We use a 1,024-bin discrete Fourier inversion, so probabilities wrap modulo 1,024 and very tiny numerical values can have roundoff errors. The first moment agrees with the direct number calculation. The lab clips roundoff at zero and displays a threshold for tiny probabilities.

## 6 · Entropy and the effect on the bounce

The test-field state evolves unitarily from the incoming pure vacuum. Its total fine-grained entropy remains zero. Ignoring the negative-charge modes yields a reduced entropy Σ n² Σⱼ [(1+νⱼ) ln(1+νⱼ) − νⱼ ln νⱼ], where νⱼ are eigenvalues of BB†. At g = 1, Ω = 4 the result is about 1.85947 nats. This quantifies entanglement across the conserved-charge partition. No photon temperature or irreversible entropy production has been calculated. A model for the thermal bath is still needed to meet Step 30's requirement.

For a diagnostic of energy, diagonalize W² at each time and project onto the instantaneous oscillator basis. Subtract its ground-state energy. The compact volume is 2π²a³. With all four occupations included and their instantaneous conformal frequencies ω, the ratio to the Friedmann density is

    R_inst = Σ n² Σⱼ ωⱼ Nⱼ / [6π² (aM)²(1+h²)].

With a_b M = 1000 in the forward reference run, this ratio is about 1.63 × 10⁻⁸ at the minimum and peaks near 3.35 × 10⁻⁸ on the sampled interval. The endpoint adiabatic particle estimate is about 6.19 × 10⁻⁹. This suggests small excitation energy at the selected scale and cutoff. This is a basis-dependent diagnostic, not a covariantly renormalized stress tensor or a bound on the change in H. Vacuum polarization, the source term in the scalar equation, pressure and coupled evolution are omitted. At fixed dimensionless parameters the diagnostic scales as (a_b M)⁻². The small number is conditional on a chosen radius.

## 7 · Two failures that matter for the original hypothesis

1. If both families survive with their chosen masses and no reactions, their late nonrelativistic energy ratio is 2(N_D + N_anti-D)/(N_V + N_anti-V) ≈ 1.99772 in the forward run. Planck 2018's base-model cold dark matter and baryon densities give 0.120/0.0224 ≈ 5.36. The comparison is illustrative. No particle decay into baryons, stability mechanism, washout, photon abundance or observational fit is included. Equal excesses do not predict the mass ratio.
2. The geometry fails independently of the particles. For a closed universe |Ωₖ| = 1/(aH)² = 1/h² away from H = 0. Since |h| ≤ s/2, |Ωₖ| ≥ 4/s² = 16 for the benchmark. This is far from the near-flat late universe inferred in conventional cosmological fits. A separate expanding phase is necessary. A local bounce can still be studied with this geometry.

A physically motivated extension would derive a transition into a nearly flat hot phase, evolve the source and produced fields together, and specify charge transfer to known matter. The sign of the rolling branch, the initial state and the origin of time remain open.

## 8 · Reproduction and verification

Run in this directory with Python 3, NumPy, SciPy, SymPy and Matplotlib. Node.js is optional for the lab checks.

    export OPENBLAS_NUM_THREADS=1
    python production.py > results.txt
    python verify.py > checks.txt
    python quadratures.py > independent.txt
    python visual.py
    node check.js > lab-checks.txt

The generator writes scan.csv, modes.csv and history.csv. The verification writes convergence.csv. It checks the background identities, the gravity-only limit, the static weak-pulse limit, phase reversal, charge conservation, canonical normalization, mode cutoff and endpoints. quadratures.py independently evolves real symmetrized covariances for four oscillators with LSODA. For the 12 selected modes and phase settings the largest absolute net charge discrepancy is below 1.5 × 10⁻¹⁰. Across all 45 runs the largest mismatch between the two net charges is below 1.2 × 10⁻¹¹. Increasing the cutoff to 24 and the endpoints to ±16 changes the reference mean by less than 3 × 10⁻⁹. These are numerical checks, not observational uncertainties. The lab logic passed all settings in a simulated document. The PNG was inspected visually. Live browser layout was not verified.

### Context and reading

- [Particle Creation in Bouncing Cosmologies](https://arxiv.org/abs/1610.04933) and [the parabolic-cylinder calculation on page 8](https://arxiv.org/pdf/0804.1988#page=8) for related free-field mode equations.
- [Enomoto and Matsuda, Asymmetric Preheating](https://arxiv.org/abs/1707.05310) for earlier work on time-varying couplings and asymmetric production.
- [Planck 2018 results VI](https://arxiv.org/abs/1807.06209), especially the abstract and Eq. 47b, for observational benchmarks.

The specific model choices, examples and scan belong to this calculation. No priority claim is made.
