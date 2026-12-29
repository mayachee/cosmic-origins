# Cosmic Origins 18 · Can a closed quantum system keep separate records?

**Yes for distinguishable records in this model. No unique expanding history follows.** For the symmetric state from Step 17, a particular vote across 601 of 65,535 scalar modes identifies which sign is in the majority with 99.9356% accuracy. The vote uses field measurements alone. An independent-record control scores 50.4602%. The total state assigns equal weight to both signs throughout the recording interaction.

![Classification accuracy as a function of sample size](record-accuracy.png)

Open **records-lab.html** offline. Try the 601-field example and the independent control, then compare memory interactions of strength 73 and 74. The graph of the pointer shows conditional means and standard deviations, not assumed Gaussian output distributions.

## 1 · What counts as a record?

There are two distinct questions.

1. Can a small part of the state distinguish the two groups? We calculate the expected accuracy of a specific measurement on a fragment. The measurement is a diagnostic of information already present.
2. Can the rest of the state still show interference between the groups when that fragment is inaccessible? We bound the interference using the same data.

Neither test requires an observer to collapse the quantum state. The two groups are defined by sign projectors, not by a quantum metric. Step 17 linked their mean stress to expanding or contracting solutions in a separate model. Here we explicitly check how a recording interaction affects that link.

## 2 · Reconstructing the state

Take N = 65,535 two-state labels. A positive or negative label is associated with a scalar mode in state ρ₊ or ρ₋. Each is purified locally, retaining an orthogonal label. The label Hamiltonian, transported to this encoded space, is

    H = −J (Σ Zᵢ)²/(2N) − h Σ Xᵢ.

Use J = 1, h = 0.5, or J = 0, h = 1 for the independent control. Z reads a label and X flips it. We choose the lowest-energy state. The interaction is assumed to be collective. It has no derivation from the observed universe.

Sign reversal is exact at finite N. The unique positive ground vector in the label basis gives two orthogonal normalized components |B₊⟩ and |B₋⟩ with equal weights. The full state is (|B₊⟩+|B₋⟩)/√2. The positive component contains every string with fewer than N/2 negative labels. Equal weights do not imply that half of real universes expand.

In the symmetric basis of normalized states with k negative labels, the diagonal is −J(N−2k)²/(2N) and the neighboring matrix element is −h√[(N−k)(k+1)]. We fold the two halves into one even matrix. Let pₖ be the normalized distribution within the positive group. Its mean alignment b = E[1−2k/N] is 0.86602013 in the coupled case, and 0.00311677 in the control.

The individual field states are the Step 16 preparations. Use one field oscillator a and one partner c in the sector Nₐ+2N_c = 64. Compute the lowest state of Nₐ − (c†a²+c a†²)/(6√32). Project the partner onto either half of its momentum axis and trace out the partner to define ρ₊ and ρ₋. The projections specify the encoding. A physical measurement need not be performed to write the joint state. The Hermite quadrature in records.py gives ρ₋ = ρ₊* in the field number basis.

## 3 · Testing fields without access to the labels

Use the two-outcome measurement with effects [1 ± sign(ρ₊−ρ₋)]/2, splitting the null subspace equally. The conditional responses are symmetric. Their contrast is

    α = ||ρ₊−ρ₋||₁/2 = 0.15088991.

A single mode identifies its own label with probability (1+α)/2 ≈ 57.54%. This differs from identifying the overall majority. For an odd fragment size r, given k negative labels in the complete state, the probability of sampling j negatives is

    H(j|k) = choose(k,j) choose(N−k,r−j) / choose(N,r).

The code uses the equivalent expression choose(r,j) choose(N−r,k−j) / choose(N,k). After summing over pₖ, the field measurement acts on each sampled label with symmetric error e = (1−α)/2. Given j, the count of reported negatives has generating polynomial

    [e+(1−e)z]ʲ [1−e+ez]^(r−j).

A majority vote errs when the count exceeds r/2. This treats the sampling correlations exactly in the model. No independence between disjoint fragments is assumed. We use a discrete Fourier transform of the polynomial and independently verify selected tails by binomial summation. Very small numerical tails below 10⁻¹² should be treated as unresolved.

| Sample | Accuracy for coupled records | What is accessed |
|---|---:|---|
| 7 sites | 99.9402% | Label signs directly |
| 7 sites | 64.0509% | Fields alone |
| 101 sites | 90.6947% | Fields alone |
| 351 sites | 99.3062% | Fields alone |
| 601 sites | 99.9356% | Fields alone |

109 disjoint 601-mode fragments fit in the full system. By permutation symmetry each has the same individual performance. This is not a claim about 109 independent experiments. It also does not imply that such an optimal single-mode measurement is practical in cosmology.

## 4 · A bound on interference

Let F be the unavailable fragment and R everything else. Define

    V_R = ||Tr_F |B₊⟩⟨B₋| ||₁.

This ranges from zero to one and bounds the difference in expectations of any norm-one observable on R between the coherent equal superposition and the corresponding incoherent mixture. If a measurement on F has effects Eᵢ giving probabilities pᵢ and qᵢ in the two groups, then

    V_R ≤ Σᵢ √(pᵢ qᵢ).

Proof. Use trace norm duality, inserting the identity ΣEᵢ on F into ⟨B₋|U_R⊗1|B₊⟩. Cauchy–Schwarz applied after √Eᵢ bounds each term by √(pᵢqᵢ) for every unitary U_R. Take the maximum over U_R. No measurement has to take place.

For 601 inaccessible field modes, the full count distributions give V_R ≤ 0.005654. This is an upper bound on the surviving cross term, not a probability or a claim of irreversible collapse. For small samples the code also computes the trace norm directly when tracing complete encoded sites including their purifying systems. These are different subsystem choices. For seven complete sites the exact numerical value is about 0.007815. The global state remains coherent in this closed construction. Access to the entire state permits a different interference experiment.

## 5 · Are the majorities stable?

The preparation Hamiltonian does not conserve majority exactly. A finite model also has no exact spontaneous breaking of the ground-state symmetry. We can still bound how quickly a projected component can leave its initial state while this Hamiltonian acts alone.

In the full symmetric basis write the positive ground amplitudes as aₖ. A product trial state with mean X = 1/2 and mean Z = √3/2 gives E₀ ≤ −0.625N in J = 1 units. In the central band |1−2k/N| ≤ 0.4 the diagonal energy is at least −0.08N. The sum of the magnitudes of the two links is at most (N+1)/2. The eigenvector equation implies

    aₖ ≤ r max(aₖ₋₁,aₖ₊₁),    r = (N+1)/(1.09N) < 1.

Following larger neighbors must exit the band. From either middle site that takes at least 13,107 steps. Since each amplitude is at most one, the middle amplitude is bounded by r^13107. Using the folded normalized middle amplitude instead adds a factor √2. In the full state the only link crossing the split has magnitude (N+1)/4. For a normalized positive projection, the residual norm ||(H−E₀)B₊|| is twice this link magnitude times the full middle amplitude. A conservative estimate uses the expression below.

    ||exp(−iHt)B₊ − exp(−iE₀t)B₊|| ≤ |t| · 2 · [(N+1)/4] · r^13107.

The bound is smaller than 10⁻⁴⁸⁵ |t| in dimensionless preparation units. It follows by integrating the Schrödinger equation. This is an upper bound, not a measured lifetime. It applies only to this idealized all-to-all preparation Hamiltonian. The independent small-N parity splitting calculations in gap.csv are illustrative. No tiny splitting was extracted by subtracting two large numerical eigenvalues at N = 65,535.

## 6 · Let an internal memory respond

In a separate stage freeze the preparation dynamics. Introduce a pointer with [X,Π] = i, a centered minimum-uncertainty Gaussian of position width σ = 0.01, and a dimensionless coupling integral τ. For each scalar mode Q = a+a†, P = i(a†−a) and [Q,P] = 2i. Define

    Dᵢ = (QᵢPᵢ+PᵢQᵢ)/2,   D̄ = ΣDᵢ/N,
    U(τ) = exp(−iτ D̄ Π),   X_out = X + τ D̄.

This reads a field correlation. The Hamiltonian contains no instruction to output a particular sign. Under time reversal both D̄ and Π reverse, leaving their product invariant. The pointer begins narrow, the interaction is postulated and its timing is imposed. We have not derived a clock, a low-entropy initial memory or a switching mechanism.

In the two local states Dᵢ has means ±d with d = 0.22295160 and common variance v = 2.13672481. Within a majority with alignment magnitude b and variance w,

    mean(X_out) = ±τ d b,
    Var(X_out) = σ² + τ²(v/N + d²w).

At τ = 1 the two means are ±0.193081, with standard deviation 0.011525. The one-sided variance bound gives error at most Var/(Var+mean²) ≈ 0.003551 for a sign decision. This guarantees at least 99.64% accuracy without assuming that the pointer output is Gaussian. It is a separate test from the 601-mode vote. Unitary evolution preserves the two sector weights. A symmetric initial state can store opposite records without choosing one.

## 7 · A measurement can also disturb the geometry test

The same unitary rescales Qᵢ by exp(2τΠ/N) and Pᵢ by exp(−2τΠ/N). With the unobserved Gaussian pointer, Var(Π) = 1/(4σ²), so each field's diagonal second moments acquire the factor

    F = exp[2τ²/(N² σ²)].

The covariance d is unchanged because Dᵢ commutes with the interaction. Ignoring this extra diagonal noise would overstate the benefit of strong recording. In the positive majority the change from the field vacuum has equal diagonal entries 1.06038475 F−1 and off-diagonal d b. The negative majority reverses that off-diagonal entry. The full-state mean has zero off-diagonal entry.

In the leading geometry the fixed-background estimate for the sign change in the weighted stress is τ ≈ 73.85. In the responding mean-stress model the positive group still gave three growing dimensions at τ = 73 and reached rapid contraction at 74. RK45 and DOP853 agreed on all 54 paired tests. This uses the majority group with the pointer traced out. It is not a simulation conditioned on the final pointer position.

| Source after τ = 1 | 3 growing | 5 growing | 7 growing | 9 growing | Rapid contraction |
|---|---:|---:|---:|---:|---:|
| Positive majority | 25 | 31 | 40 | 21 | 1 |
| Negative majority | 0 | 0 | 0 | 0 | 118 |
| Full mean | 0 | 0 | 0 | 0 | 118 |

These are deterministic counts on the Step 15 catalogue. The figures do not represent the probabilities of universes. The geometry is classical in these calculations. We neglect the energy of the pointer, its switching apparatus and the records, metric fluctuations, inhomogeneities and the response of the reference vacuum. Only the effect of recording on the field covariance is included. This is a sensitivity test, not a self-consistent quantization of geometry.

### Gravity conventions for replication

The catalogue contains 118 reference products satisfying K = xᵢ−2aᵢxᵢ² and 4K + W = λ with λ = 0.775, aᵢ = (nᵢ/3)², xᵢ = Rᵢ⁻² and W = Σaᵢxᵢ². The circle starts at 1/√K. Initial geometric rates vanish. A common radius correction restores the constraint with the field energy. The leading geometry has fluxes (0,2,4,6). Write hᵢ for the logarithmic sphere growth rates and H for the circle rate.

    Θ = H + 2Σhᵢ,     L = (λ−W)/4 + (ρ−p)/8,
    Ḣ = L−ΘH,        ḣᵢ = L+2aᵢxᵢ²−xᵢ−Θhᵢ.

The scalar solutions u obey ü + Θu̇ + m²u = 0, m² = 0.009137131379117905. Their initial values use the regular reference slope in field.py. For covariance change Δ, the model uses ρ and p equal to half of 0.0001 times u̇ᵀΔu̇ plus or minus m²uᵀΔu respectively. Runs stop at Θ = −2 or t = 700. The first criterion denotes rapid contraction, not a proof of a singularity. Growth requires H > 10⁻⁵ and fixed-point residuals below 10⁻⁶ as specified in gravity.py. One circle and one two-sphere growing means three growing directions.

## 8 · Reproduce and audit

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. Run the following in order from the extracted folder. The final test needs Node.js. Set OPENBLAS_NUM_THREADS=1 if multithreaded linear algebra competes with process-level parallelism.

    python records.py
    python dynamics.py
    python validate.py
    python backreaction.py
    python visual.py
    node check.js

- fragments.csv contains 46 fragment comparisons. The omitted numerical occupation tails are checked in records.py. The field vote is an achievable strategy. A collective measurement could do better.
- validate.py checks small-system partial traces against full matrices and checks the noisy vote by direct probability summation. Maximum full partial-trace discrepancy was below 6 × 10⁻¹⁵. Independent vote checks agreed to within 4 × 10⁻¹⁴.
- dynamics.py writes pointer.csv, persistence.csv and gap.csv. The dimensionless preparation time, pointer coupling integral and cosmological time are distinct.
- response.csv contains 354 catalogue integrations and 108 leading-geometry tests. The maximum sampled constraint error was below 4 × 10⁻¹⁰. The lab uses precomputed values. check.js checks 122 views in a mock document.

### Research context

[Zwolak, Riedel and Zurek on spin environments](https://arxiv.org/abs/1603.01916) and [Blume-Kohout and Zurek on redundant information](https://arxiv.org/abs/quant-ph/0408147) give background on records and distinguishability. [The Stanford Encyclopedia of Philosophy on decoherence](https://plato.stanford.edu/entries/qm-decoherence/) discusses why loss of local interference does not by itself supply a unique outcome. These sources motivate the questions. The numerical results here are specific to the project.

**Remaining test.** Let a quantum variable for geometry participate in the joint evolution. Then check whether histories of that variable remain distinguishable at multiple times, including the effect of the recording energy. Reliable records of an internal sign are one part of that problem.
