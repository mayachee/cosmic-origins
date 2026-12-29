# Cosmic Origins 21 · How much initial order does a record need?

**One reliable answer can fit in a memory that is almost never entirely blank.** In the example, just 0.686% of nine-bit registers start at 000000000. A simple writer and majority vote store one equally likely binary answer with 99.202% accuracy. We can also prove that the same initial resource cannot preserve **two independent fair answers** at 99% accuracy each under the closed writing rules below.

![Distribution of the number of ones after each input](constraint-memory.png)

Open **constraint-lab.html** offline. Select *All states* to remove the preparation bias or *Free bits* to set the energy cost to zero. Reversing the rotation leaves the probabilities unchanged.

## 1 · What Step 20 permits

Step 20 started with blank memories. Its regulated Hamiltonian has the form H = H₀ + Σ Bᵢ Xᵢ. Here Xᵢ flips memory i, and H₀ and Bᵢ act only on the other degrees of freedom. Thus [H,Xᵢ] = 0 for every i. Any normalized spectral ensemble ρ = f(H)/Tr f(H) commutes with the flips. A measurement or filter acting on geometry and matter alone preserves that symmetry, even after conditioning on a selected outcome of nonzero probability.

For any readout string z and bit mask b, the product Xᵇ maps z to z XOR b. Trace invariance gives

    P(z) = Tr(ρ Π_z) = Tr(ρ Xᵇ Π_z Xᵇ) = P(z XOR b).

All 2ⁿ strings are equiprobable. Thus **P(all zero) = 2⁻ⁿ** for these preparations, regardless of the selected energy window or volume filter. With nine bits this is 1/512 or 0.1953125%. This argument also applies conditionally on the scalar label. The fixed readout cannot distinguish the labels. The conclusion is about these ensembles and this readout basis. An arbitrary pure state in a degenerate energy subspace need not share the symmetry. A pure X eigenstate can have zero von Neumann entropy and random Z readout. Entropy alone does not mean readiness.

## 2 · Change the physics and test the assumption

For a tractable counterexample, replace Step 20’s continuous geometry with a finite ladder. This is a separate toy model inspired by the opposite energy signs in a gravitational constraint. Its spectrum, multiplicities and writer are postulated. No Einstein equation or observational measurement selects them.

There are n = 9 memory bits, m = 96 background bits and a compensating level j with energy −j in common units. A memory one costs d, and a background excitation costs one. K counts memory ones and L counts background excitations. Impose the constraint

    C = L + d K − j = 0,       0 ≤ j ≤ m + nd.

Each pair of binary strings has exactly one allowed level. The physical dimension D is therefore 2¹⁰⁵, excluding the independent input. Counting all allowed basis states equally gives the uniform register for every d. The negative term cancels the positive energies without preferring any string. This result depends on one state per compensating level and a ladder long enough to accommodate every pair.

Now **choose** an initial ensemble uniform over j ≤ J. It is the normalized projector onto that part of the physical space. During writing the full ladder remains available. Making J a permanent wall instead would invalidate the flip operation at the wall.

The number of configurations with k memory ones is exactly

    Wₖ = binom(9,k) Σ_{ℓ=0}^{min(96,J−dk)} binom(96,ℓ).

An empty sum is zero. Define R = Σ Wₖ and pₖ = Wₖ/R. The initial entropy deficit is Δ = log₂(D/R) bits relative to the uniform physical ensemble. It measures restriction of the starting state space. It is neither heat production nor an estimate of the entropy of the real universe.

| d | J | All zero | Correct full vote | Initial deficit |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 32 | 0.195% | 50.000% | 10.455 bits |
| 8 | 32 | 99.391% | 100.000% | 19.447 bits |
| 8 | 76 | 0.686% | 99.202% | 1.812 bits |
| 8 | 96 | 0.236% | 60.303% | 0.271 bits |
| 8 | 168 | 0.195% | 50.000% | 0 bits |

The free-bit control has a large global deficit and no useful memory bias. At d = 8, J = 76, the fraction of physical states retained is 28.488%. The memory's own entropy is 7.805 of 9 bits. The most common initial weight is three ones. The example was selected to illustrate the distinction between order and blankness, with no estimate of its cosmic likelihood.

## 3 · A constraint-preserving writer

A separate input S is independent and equally likely to be 0 or 1. For each physical basis state define Fᵢ to flip bit i and shift j by +d if it was zero and −d if it was one. Leave the background untouched. This maps physical states to physical states, commutes with the constraint on that space and is its own inverse. The Fᵢ commute because their shifts add. For input 0 do nothing. For input 1 apply

    U(θ) = exp(−i θ Σᵢ Fᵢ).

At θ = ±π/2 it complements every bit up to a common phase. The observed output is the majority vote. A string with three ones becomes a string with six ones when the input is 1. Both input values are then read correctly. The success probability at full rotation is Σₖ₌₀⁴ pₖ. Some starting strings have five or more ones and produce the opposite answer.

For arbitrary θ the probability of each bit changing for a fixed input string in the high branch is sin²θ. Conditional on k starting ones, subtract a binomial count of losses from k and add a binomial count of gains from the 9−k zeros. Distinct flip subsets give distinct final strings. The code convolves these counts and averages over the initial ensemble. Reversing θ leaves all measured probabilities unchanged. The rotation is a chosen writing operation, with no derivation of a time parameter or its orientation.

**Why the preparation matters.** Any unitary mapping the complete physical space into itself leaves its normalized identity unchanged. Starting with that ensemble, no input-controlled choice of such unitaries can write a readable record in the target. The input must be excluded from the final readout, otherwise reading it directly would bypass the question.

## 4 · A bound on the number of records

Let the initial target state have entropy S in bits on a D-dimensional physical space. For every input string A of r independent fair bits, let the target evolve by an input-dependent unitary on that same space. Read a fixed complete basis of the target, obtaining Y. Each conditional state retains entropy S. In a fixed basis its measurement probabilities are a doubly stochastic mixture of its eigenvalues, so H(Y|A) ≥ S. Also H(Y) ≤ log₂ D. Therefore

    I(A;Y) ≤ log₂ D − S = Δ.

If each input bit can be estimated from the same output Y with error at most e ≤ 1/2, each conditional bit entropy is at most h₂(e), where h₂ is binary entropy. To see this, knowing Y and whether the guess was wrong determines the bit. Subadditivity gives H(A|Y) ≤ r h₂(e). Combining the two inequalities gives

    r [1 − h₂(e)] ≤ Δ.

At e = 0.01, each independent answer requires at least 0.919207 bits. Two require 1.838414 bits. The example has only 1.811568 bits. It can hold one such answer by the explicit protocol and cannot hold two under these conditions. The bound allows reading the entire target in a fixed basis, so it also covers a majority vote on the memory subset. Fresh low-entropy ancillas, discarding entropy outside the target or accessing the original input would change the accounting. This is a simultaneous storage bound. It does not limit how often one can overwrite a single answer.

## 5 · How much selection is necessary for a specified goal?

The slider uses a hard initial limit. We also optimize over **all probability distributions on j**, uniform over the basis states of each level. This is still a restricted class of preparations. Let qⱼ be that level’s fraction of the unrestricted space and aⱼ its conditional success rate for either blankness or a majority of zeros. For chosen level weights pⱼ, the deficit is the relative entropy D₂(p‖q). For any target P above the unrestricted rate and below the maximum possible conditional rate, choose β > 0 so that

    p*ⱼ = qⱼ exp(βaⱼ)/Z,     Σ p*ⱼ aⱼ = P.

The mean increases with β because its derivative is the variance of a. For any p meeting or exceeding P,

    D₂(p‖q) = D₂(p‖p*) + [β Σ pⱼaⱼ − ln Z]/ln 2
             ≥ [βP − ln Z]/ln 2.

Equality holds at p*. This proves the minimum within the stated family. The numerical solver finds the scalar β. At d = 8 the results are

| Goal | Minimum deficit for level weights | Lower bound with unrestricted selection |
| --- | ---: | ---: |
| 99% probability of all nine zeros | 17.5217 bits | 8.8292 bits |
| 99% success on the majority vote | 1.6314 bits | 0.9192 bits |

The last column follows by grouping states into success and failure and evaluating the binary relative entropy from the unrestricted probability, 1/512 or 1/2. This bound can be attained if selection directly favors the successful strings. The optimized level weights are mathematical designs. No natural law selecting them was derived.

## 6 · Reproduce and check

Run in this directory using Python 3 with NumPy, SciPy and Matplotlib. Node is optional.

    python constraint.py
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-tests.txt

- limits.csv contains exact state counts and floating-point readouts for 825 choices. The column ready is the initial probability of a majority of zeros. writing.csv contains 1,407 rotations and includes the best accuracy for a decoder using just the number of ones.
- optima.csv contains 30 optimizations. weights.csv gives the corresponding probability profiles and their conditional success rates.
- verify.py exhaustively enumerates 36 small counting problems and checks a three-bit spectral filter. It tests the full constrained matrix exponential for three memory bits and compares a nine-bit 512-state quantum calculation with the counting formula. The maximum nine-bit discrepancy was below 8 × 10⁻¹⁶. Independent dual minimization for the two 99% targets reproduced the deficits within 10⁻⁸ bits.
- check.js tested normalization for 165,825 slider combinations and compared 1,407 displayed accuracies with Python in a mock document. The chart was visually inspected. Live browser layout was not verified.

## What remains open

Why would a cosmological state have the required bias? The finite model moves that question to the level weights and the spectrum. A useful next test is to derive the level density from a specified gravitational Hamiltonian, vary the regulator, and check whether the required bias survives without selecting a low-energy range by hand. A persistent arrow also needs more than one reversible readout.

For context, see [Thermodynamic Asymmetry in Time](https://plato.stanford.edu/entries/time-thermo/) on the low-entropy boundary problem and [Popescu, Short and Winter](https://arxiv.org/abs/quant-ph/0511225) on global constraints and typicality. Our counts concern a stated ensemble. We have not proved typicality for individual cosmological wave functions. All numerical results here belong to this finite model.
