# Cosmic Origins 26 · Can a quantum record last?

**A detector with an internal phase reference can record the sign of a three-mode correlation without an external switching pulse. A written memory can still carry almost no useful information about the sign.** This is an exact example in a designed quantum system. It leaves the origin of the apparatus and its initial conditions open.

![Probability of finding all three memories marked](record-lifetime.png)

Open **readout-lab.html** offline. Try **Enlarge signal**, then **Erase phase**. The probability of having three marks stays fixed while the chance of a correct answer falls to 50%. Try **Enlarge signal** again, then **Short path**. Now the trigger can come back and erase the marks.

## 1 · The question and the input

We receive one of two equally likely three-mode states, with s = +1 or −1 and x positive.

    |ψ_s⟩ = (|000⟩ + s x |111⟩) / √(1+x²)

Particle counts have identical probabilities for both signs. The product of the three Pauli X observables instead has mean 2s x/(1+x²). No single mode or pair suffices because tracing out even one mode kills the off-diagonal term. The useful information is in a comparison of three records.

Step 25's illustrative normalized third moment had magnitude κ = 1.821014181218741 × 10⁻⁸ for N = 128, angle zero, ε = 0.001 and the unit box setting. This was a selected bulk interaction involving a redefined scalar variable and two tensor modes. Here x = κ/2 matches that moment to leading order. The moment alone cannot establish the state. We assume stationary gaps, truncate each mode to zero and one, and replace field evolution by a prepared input. x = 0.3 and 1 are large detector tests. None of these values is an observation. Step 25 tracked the population of a single memory after a different operation. Here we use all three pointers and score sign discrimination.

## 2 · Why an energy counter fails

Let the three gaps be ℏω_i > 0. Free evolution for Δt = π/(ω₁+ω₂+ω₃) maps one hypothesis to the other. Suppose the detector starts independent of the input and stationary under its bare Hamiltonian. Assume the interaction's unitary and final pointer observables commute with the sum of the bare energies. Then the two joint inputs are related by a common bare time translation. Moving this translation through the evolution and around the trace makes every output probability equal. No such protocol beats a coin flip.

This restriction concerns a particular symmetry, not all autonomous dynamics. The construction below keeps the energy symmetry but supplies a phase reference. A joint time shift of signal and references leaves all predictions unchanged, so no external absolute phase is needed. Averaging the references independently of the signal removes the needed relative coherence.

## 3 · An internal reference and an autonomous writing operation

Each mode has its own d-level reference at energies nℏω_i with n = 0,…,d−1. Take independent amplitudes

    r_n = √(2/(d+1)) sin((n+1)π/(d+1)) exp(i n φ_i).

For n = 1,…,d−1, |0,n⟩ and |1,n−1⟩ have identical total energy. Let P₊ and P₋ project onto the respective sums of the symmetric and antisymmetric one-dimensional subspaces, spanned within each pair by (|0,n⟩ ± |1,n−1⟩)/√2. The leftover states |0,0⟩ and |1,d−1⟩ span P_?. Each energy-degenerate pointer has four possible labels, blank, +, − and ?. Define

    W = Σ_a P_a ⊗ Swap(blank,a),     a ∈ {+, −, ?}.

Orthogonal projectors add to identity and each swap is its own inverse. Thus W is unitary, W² = I and W commutes with the bare energy. The pointer starts blank.

For each detector introduce a path of L sites, occupied by one moving trigger initially at site 0. Use a time-independent Hamiltonian with positive hopping energy J and a degenerate bare path.

    H = H_bare − J [ |1⟩⟨0| ⊗ W + Σ_(j=1 to L−2) |j+1⟩⟨j| ⊗ I + Hermitian conjugates ]

The three Hamiltonians act on separate factors. Conjugating the free hopping Hamiltonian by the unitary that applies W at every site except 0 gives exactly H. Thus measuring the trigger away from 0 gives the written state, and finding it back at 0 gives a blank. Tracing the trigger produces the corresponding mixture. There is no pulse or schedule in H. Blank pointers, localized triggers and aligned references are prepared resources. The final comparison of pointer labels is an inference rule. No internal observer or automatic comparison circuit is assumed to form.

## 4 · Memory lifetime

Write τ = Jt/ℏ. The free path eigenvectors have components proportional to sin((j+1) k_m) for k_m = mπ/(L+1). Expanding the initial endpoint state gives the return amplitude and the probability M of finding three nonblank pointers at a snapshot.

    A_L(τ) = [2/(L+1)] Σ_(m=1 to L) sin²(k_m) exp(2i τ cos k_m)
    F = 1 − |A_L|²,      M = F³.

The cube follows from three independent trigger motions after the unitary change of basis. At L = 2, F = sin²τ. A fully written record at π/2 is completely gone by π. Finite paths have recurrences. For a semi-infinite path the sum becomes (2/π) times the integral from 0 to π of sin²k exp(2iτ cos k) dk. The Bessel integral gives A∞ = J₁(2τ)/τ with A∞(0) = 1. Since |J₁| ≤ 1, M ≥ (1−τ⁻²)³ for τ ≥ 1, tending to one.

**Finite-time guarantee.** The endpoint moments of the L-site and semi-infinite adjacency matrices agree through degree 2L−1. A closed walk visiting the first missing site takes at least 2L steps. Both matrices have norm at most 2. The Taylor integral remainder for each unitary exponential, whose norm along real time is one, therefore gives

    |A_L − A∞| ≤ 2 (2|τ|)^(2L) / (2L)!.

For L = 64 and 10 ≤ τ ≤ 20 this difference is below 6.01 × 10⁻¹¹, so M ≥ [1 − (0.1 + 6.01 × 10⁻¹¹)²]³ > 0.97029. This is a bound at every chosen observation time. It does not bound a continuously monitored history. The probabilities are even in time, and the dynamics gives no preferred direction of time.

## 5 · What the records tell us

After tracing over a reference, the difference P₊ − P₋ induces a zero-diagonal qubit observable with off-diagonal element Σ_(n=1 to d−1) r_n* r_(n−1) = V exp(−iφ_i). For the chosen amplitudes V = cos(π/(d+1)). This follows by maximizing Σ |r_n r_(n−1)| over unit vectors. Its real quadratic form is the path matrix with off-diagonal entries 1/2, whose largest eigenvector is the normalized sine above. Equal amplitudes give V = 1−1/d. Dephasing gives zero with unchanged populations.

Multiply the three signs. Use a fair guess whenever any pointer is blank or inconclusive. No trial is discarded. The signed product has expectation M V³ cos(Φ) 2s x/(1+x²), where Φ is the sum of the offsets. Thus for the fixed decoder

    P(correct) = 1/2 + M V³ cos(Φ) x/(1+x²).

An offset of π inverts the rule. A known negative cosine can be compensated by reversing the guesses. For aligned references the product rule is optimal given these pointer labels, because only the three-sign outcomes have unequal likelihoods and their likelihood difference has the sign of the product. This does not establish optimality among other detector designs.

| Setting at τ = 10 | All marked | Correct for x = 1 | Correct for Step 25 example |
| --- | ---: | ---: | ---: |
| L = 8, aligned d = 8 | 4.34% | 51.80% | 50.00000003% |
| L = 64, aligned d = 8 | 99.99% | 91.48% | 50.00000076% |
| L = 64, dephased d = 8 | 99.99% | 50% | 50% |

**A limit even for a perfect instrument.** Two equally likely pure states of overlap r = |1−x²|/(1+x²) have a difference of density matrices with nonzero eigenvalues ±√(1−r²). Projecting on the positive eigenspace maximizes the difference in outcome probabilities. For n independent copies of the same hypothesis, replace r by rⁿ. The maximum success is (1+√(1−r^(2n)))/2. Reaching 95% for the weak benchmark needs about 5.01 × 10¹⁵ independent identical copies even with an unrestricted joint measurement. This is a mathematical resource estimate. Actual cosmological modes are neither guaranteed identical nor independent, and a sky survey would require its own statistical model.

## 6 · Checks and reproduction

Run from this directory with Python 3, NumPy, SciPy, Matplotlib and mpmath. Node.js is optional for the interface checks.

    export OPENBLAS_NUM_THREADS=1
    python readout.py > benchmark.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- history.csv contains the path probabilities. scores.csv lists 10,368 parameter settings. A length of zero denotes the semi-infinite path.
- verify.py builds and exponentiates the single-detector Hamiltonians including unequal gaps. It combines their exact local effects on the entangled input and enumerates all 64 outcomes for both signs across 135 settings. It checks the energy commutator, unitarity, reference eigenvalues, echo, time reversal and high-precision copy thresholds. The maximum absolute error for the probability and bias comparisons was 1.34 × 10⁻¹⁵ or smaller.
- check.js runs the lab script with a simulated document. All 10,368 scores, 12,008 graph samples and four buttons passed. The static chart was checked visually. The browser executable was unavailable, so the live page layout remains unverified.

## 7 · What would make this cosmological?

A Fourier mode extends over space. Separate couplings to three such modes are not spatially local interactions. A stronger next test would use a finite detector following a physical trajectory, a local curvature observable measured in its frame, and a reference prepared by specified matter dynamics. Calculate the sign-dependent response after finite spatial averaging, expansion and noise. Check whether a long-wavelength coordinate rescaling cancels. The model here proves neither spontaneous formation of such detectors nor permanent classical records, the emergence of time, or an initial state for our universe.

### Background reading

- [Maldacena, Non-Gaussian features of primordial fluctuations in single field inflationary models](https://arxiv.org/abs/astro-ph/0210603) for the inflationary three-point context.
- [de Falco and Tamascelli, Grover's algorithm on a Feynman computer](https://arxiv.org/abs/quant-ph/0610130) for autonomous cursor dynamics.
- [Marvian and Spekkens, Modes of asymmetry](https://arxiv.org/abs/1312.0680) for symmetry and phase references.
- [Marvian and Spekkens, A no-broadcasting theorem for quantum asymmetry and coherence](https://arxiv.org/abs/1812.08766) for limits on treating a bounded reference as a freely reusable resource.

These references motivate ingredients. The numerical results above are calculations for this particular example.
