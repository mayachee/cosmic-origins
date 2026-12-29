# Cosmic Origins 22 · Can gravity supply a ready memory?

**In this closed radiation model, small size alone gives only a weak bias.** With equal weight per allowed state, the best decoder for the Step 21 writer succeeds 50% of the time before any selection. Keep every size up to a threshold Q, with 0 < Q ≤ 1 in oscillator units, and its accuracy stays below **56%**. A narrow size band can do much better, but even that stays below **91%** throughout this interval. Neither yields the 99.20% obtained by imposing the old energy restriction.

![Two ways of selecting small geometries](size-and-memory.png)

Open **scale-lab.html** offline. The orange curve is the limit of shrinking a band around Q. At Q = 0.080 with the Neumann rule, the orange accuracy is 90.661%. The green curve takes all sizes from zero to Q and gives 55.869%. That green selection retains about 0.303% of the original probability. The narrow-band probability itself tends to zero as the band shrinks. Sharp peaks occur because the squared wave functions of different levels have different nodes. Integration averages over the peaks.

## 1 · What changed from Step 21?

We retain 9 memory bits, 96 background bits and the energy cost ratio d = 8. We now derive an equally spaced gravitational spectrum in one reduced theory rather than simply imposing a compensating ladder. This gives a precise test of one mechanism. The choice of the matter spectrum, its matching to gravity, the state weights and the measurement rule remain physical assumptions. This experiment does not address every mechanism for low entropy.

Take a closed, homogeneous, isotropic universe with radiation and zero cosmological constant. In a conventional choice of dimensionless units, the constraint for a > 0 is

    −p_a²/(12a) − 3a + E_rad/a = 0.

Choose conformal lapse before quantization, multiplying by a. With q = √6 a, p_q = p_a/√6 and ℏ = 1, the constraint is

    C = E_rad − H_g,      H_g = (p_q² + q²)/2,      q ≥ 0.

This is a half-line harmonic oscillator on L²(dq). The two choices tested are

| Boundary at q = 0 | b | Full-line oscillator index n | Energy |
| --- | ---: | --- | --- |
| Neumann, vanishing derivative | 0 | 2j | 2j + 1/2 |
| Dirichlet, vanishing value | 1 | 2j + 1 | 2j + 3/2 |

Here j starts at zero. These are two distinct choices from a larger family. A half-line wave function is √2 times the appropriate normalized full-line Hermite wave restricted to q ≥ 0. The boundary condition and operator ordering are part of this reduced quantization.

We choose conformal radiation energy E_rad = b + 1/2 + 2(ℓ + dk), where k counts memory ones, and ℓ counts excited background bits. The offset changes with b to preserve matching. The two runs therefore compare matched models. Changing only the boundary rule while holding that offset fixed would eliminate exact matches. For an arbitrary detuned finite matter spectrum, the exact physical subspace can even be empty. We have not derived a microscopic theory of these bits or their tuning.

Each matter string z gives exactly one physical state |z⟩|j = ℓ+dk⟩. All allowed j lie between 0 and 168 because of the finite matter content. Keeping gravity levels 0 through 168 is exact here. Extending to 200 leaves the result unchanged. This is not a convergence test in the number of matter modes.

## 2 · What is counted and what is measured?

The default state is the normalized identity on the 2¹⁰⁵-dimensional physical space. This is a hypothesis about preparation. The constraint by itself specifies a space, not a unique state. With one matched gravitational state per string, k has probability binom(9,k)/512. Thus a completely blank register has probability 1/512 and every bit pattern is as likely as its complement. There is no preference for a usable record.

We assign a size event B the positive operator obtained by sandwiching the multiplication operator 1_B(q) between projectors onto the constraint subspace. On the physical string basis it is diagonal with entries

    f_j(B) = ∫_B |ψ_(2j+b)(q)|² dq.

This defines a particular measurement on the physical subspace. Its effects sum to the physical identity for a partition. We use the conditional mixture from the square-root update, or equivalently reweight the initial classical labels by f_j. A different measurement or clock construction could change the answer. It is not a time history or a probability for the first instant. There is no physical claim about a measurement made before the Big Bang.

For the uniform ensemble the unnormalized weights after selection are

    W_k = binom(9,k) Σ_{ℓ=0}^{96} binom(96,ℓ) f_(ℓ+8k)(B).
    p_k = W_k / Σ W_r.

Given a fair input bit, the Step 21 writer leaves every memory bit alone for 0 and complements all nine for 1. It also updates j to the matched level for the new string. This is a permutation of the full physical basis. Selection applies to the preparation, with no wall enforced on the subsequent writing operation. The decoder only sees the nine final bits. It knows the filter rule, without access to the precise q within the selected range, the background or the input.

For input 0 the output weight distribution is p_k. For input 1 it is p_(9−k). Strings of the same weight are equiprobable. The best possible readout for this writer compares the two likelihoods for every observed string. With equal input probabilities,

    A_best = Σ_{k=0}^4 max(p_k,p_(9−k)).
    A_majority = Σ_{k=0}^4 p_k.            P_blank = p_0.

The memory states are diagonal, so a more general measurement on the same register cannot improve this discrimination. The bound does not cover other encoders, extra resources or measurements on the joint universe.

## 3 · A proof for all thresholds between the plotted samples

**Theorem for this finite model.** For either matched boundary rule, default equal state weights, and d = 8, the following strict upper bounds hold for selections of positive probability.

| Selection in 0 < q ≤ 1 | Best accuracy | Initial all-zero probability |
| --- | ---: | ---: |
| Any nonnegative size filter, including a narrow band | 91% | 2.60% |
| A cutoff q ≤ Q, or any bounded nonnegative filter decreasing with size | 56% | 0.34% |

The first line also bounds the limiting density readout at every positive q in the interval. These are conservative upper bounds, not fitted maxima. The second line assumes the filter is zero outside the tested interval.

**Polynomial reduction.** Set y = q². Remove the common positive factor 2 exp(−q²) q^(2b)/√π from the ten point weights. The remaining polynomials P_k(y) have degree at most 336. The polynomial for level j uses the physicists’ Hermite polynomial H_n, n = 2j+b,

    [H_n(q)/q^b]² / (2^n n!),
    H_n(q)/q^b = Σ_{r=0}^j (−1)^(j−r) 2^(2r+b) n! y^r / [(j−r)! (2r+b)!].

Multiplying all terms by the same 2^(336+b) (336+b)! clears denominators. For the cutoff proof first omit the Gaussian and integrate q^(2b) P_k(q²) from 0 to Q. Divide out Q^(2b+1). This replaces the coefficient of y^i by itself divided by 2i + 2b + 1, now with y = Q². A common least common multiple makes all coefficients integers.

**Exact arithmetic.** On each dyadic subinterval of y ∈ [0,1], write the resulting polynomials in local coordinates t ∈ [0,1] in the nonnegative basis t^i (1−t)^(336−i). For the ten coefficients at each i, call them w_k and put D = Σ w_k. The code checks D > 0 and the claimed rational bounds on Σ max(w_k,w_(9−k))/D and w_0/D using integer multiplication. Individual coefficients need not be positive. The basis functions are nonnegative. The maximum of sums never exceeds the sum of maxima. Thus each coefficient test implies the same bound for the polynomial values throughout the subinterval. Where the tests are inconclusive the code bisects and retries. All branches passed, covering [0,1] exactly.

**Restoring the Gaussian.** Every nonnegative decreasing weight g(q) on this interval is a positive mixture of initial intervals, up to endpoint conventions. For the Gaussian this follows immediately from

    exp(−q²) = exp(−Q²) + ∫_q^Q 2s exp(−s²) ds     for 0 ≤ q ≤ Q.

The maximum-of-sums inequality again preserves the bounds when mixing. The same argument applies to multiplying by any nonnegative decreasing acceptance function. For arbitrary nonnegative filters the pointwise proof gives the first line directly. The bound for the merged window assumes the decoder sees the selected memory alone. Giving it the value of q at every trial changes the available information.

**Audit.** certify.py performs all comparisons with integers. Run without Python optimization flags. certificate.json lists the intervals and rounded diagnostic upper bounds. A row [l,h,A,B] covers y from l/2^h to (l+1)/2^h. The integer tests in the program give the proof, independent of the rounded JSON summaries.

## 4 · How much comes from the assumptions?

| Prior before a size measurement, d = 8 | Entropy deficit vs uniform | Blank probability | Best accuracy |
| --- | ---: | ---: | ---: |
| Equal weight per physical state | 0 bits | 0.1953% | 50.00% |
| Equal weight per occupied level, divided among its states | 18.1935 bits | 27.0594% | 50.00% |
| Equal weight per state through level 76 | 1.8116 bits | 0.6856% | 99.2022% |

Under equal level weights both all-zeros and all-ones strings are favored equally, since complementing background and memory maps j to 168−j. This explains how a large entropy deficit can coexist with an unreadable record for this writer. The level 76 restriction selects a preferred orientation by construction. When it is removed, the 99.20% result disappears.

Boundary conditions also matter. As Q tends to zero, the ordinary majority accuracy tends to 52.9883% for Neumann and 47.0694% for Dirichlet. In the latter case inverting the majority decision gives 52.9306%. At zero itself a point has probability zero. The limits are determined by the leading wave densities near zero. The Neumann weights are proportional to binom(2j,j)/4^j. For Dirichlet, after factoring out q², there is an additional factor 2j+1.

The 56% figure is specific to the stated costs. At d = 12 the sampled Neumann threshold accuracy reaches about 57.37%. The other cost scans are numerical tests. We do not extend the theorem to them.

## 5 · Reproduce the calculations

Run with Python 3.11 or later, NumPy, SciPy with cumulative_simpson and Matplotlib. Node is optional for the lab checks.

    export OPENBLAS_NUM_THREADS=1
    python scale.py
    python certify.py > proof.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- scale.py computes wave functions by normalized Hermite recursion and integrated probabilities by an analytic recurrence. scans.csv includes the cost and boundary scans. Refined point maxima are numerical estimates. windows.csv gives selected threshold results. priors.csv and cutoff.csv isolate counting choices. Only the default equal-state d = 8 model is certified.
- verify.py checks an independent generalized Laguerre representation and adaptive integration of individual levels. Maximum absolute discrepancy for sampled conditional probabilities was below 8 × 10⁻¹³. It also compares Simpson integration for the 1,000 thresholds, checks all 512 readout patterns and verifies normalization.
- visual.py produces the illustration and embeds lab-data.json in the offline HTML. check.js checks 36,000 plotted values, 414 interface views and four buttons using a mock document. The static chart was inspected visually. The live browser layout was not tested.

## 6 · Interpretation and sources

The physics background is [Nivaldo Lemos, Radiation-Dominated Quantum Friedmann Models](https://arxiv.org/abs/gr-qc/9511082), particularly sections 3 and 5 on oscillator quantization and boundary conditions. For a broader review see [Claus Kiefer and Barbara Sandhoefer, Quantum Cosmology](https://arxiv.org/abs/0804.0672). The register, spectral tuning, conditional measurement, optimization and bounds in this folder are calculations for this project.

This addresses one part of the question about emergent time in QUESTIONS.md. A small scale factor has no intrinsic past or future label. Homogeneity is assumed. We did not compute gravitational entropy including spatial fluctuations, select the universe's wave function, or establish a bounce. The next physical test is whether a bias survives replacing the specially matched finite energies with a continuous radiation sector and a specified state measure. Such a test must separate a prediction of the Hamiltonian from a preference put into the state distribution.
