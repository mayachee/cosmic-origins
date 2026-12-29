# Cosmic Origins 24 · Can hidden correlations prepare a memory?

**Yes, under an assumed interaction.** Nine initially fair memory bits become useful when a reversible interaction converts a three-mode correlation into a preference for one bit value. In a finite model, a completely uniform preparation stays uniform. The interaction redistributes existing order. It does not explain where primordial order came from.

![Individual bit probabilities for two starting patterns and an independent control](correlation-transfer.png)

Open **correlation-lab.html** offline. At half π compare the two-level shared geometry model with the boson model that starts with zero or one excitation. Then switch from single-bit probabilities to voting accuracy. The two numbers refer to different experiments.

## 1 · A controlled comparison

Question 6 of QUESTIONS.md asks whether time and space can emerge. Here we ask a narrower question. Could a subsystem acquire useful order when no memory bit, field mode, or pair of field modes has an initial bias? The evolution parameter and spatial modes are assumed. We do not derive a clock or the number of dimensions.

Each of nine cells contains one memory bit M and two groups of three field modes. Each group contains one radiation mode and two tensor modes. Only group A interacts. Group B is a reference carrying the opposite pattern. A dot in the lab means that a mode is occupied.

- Even A draws uniformly from 000, 011, 101 and 110. Reference B independently draws from the four odd strings.
- Odd A interchanges the roles. Every mode, every pair of modes and the distribution of the initial shared geometry are the same as in the even preparation. The geometry distribution agrees because exchanging equal-energy groups leaves their summed excitation count invariant. This does not mean that all joint statistics involving the geometry agree.
- The independent control chooses all six field occupations independently and fairly. It removes the hidden parity constraint. Its initial geometry distribution can differ from that of the two parity tests.

Cells are independently sampled at the start. Memory labels are uniform and independent of the field labels. The gravitational level is fixed by those labels. The memory and geometry are therefore correlated from the start. The parity constraint is classical statistical information. No initial entanglement is required.

## 2 · What changed from Step 23?

We retain the half-line oscillator level Eⱼ = 2j + 1/2, a memory cost of 16 and tensor frequency 6 on the unit three-sphere. The calculation specializes the radiation background to a fixed conformal energy 2J₀ + 1/2, selecting radiation modes of frequency 6 above that background. It does not integrate over the continuous radiation densities of Step 23. The n = 6 tensor shell has 2(6²−4) = 64 polarizations and angular modes together. We use 36 distinct tensor slots and assume enough radiation slots.

Let K be the total number of memory ones and L the number of field excitations, including the reference. The free constraint is

    C = (2J₀ + 1/2) + 16 K + 6 L − (2j + 1/2) = 0,
    j = J₀ + 8 K + 3 L.

We work in the basis of physical labels satisfying this relation. In the two-level version there are 2⁶³ such labels. The chosen interaction in one active group converts

    |1,000,j⟩  ↔  |0,111,j+1⟩.

A memory excitation loses 16 units and the fields gain 18. The compensating geometry increases by 2. The free constraint is preserved exactly, including for the inverse transition. The interaction is a product of a memory lowering operator, three field raising operators and a geometry raising operator, plus its adjoint. This is a nonlinear coupling between degrees of freedom. The quantum evolution of the joint state remains linear and unitary.

For the Neumann oscillator, the raising part of q² connects even oscillator indices 2j and 2j+2. In units in which its matrix element at J₀ is one, the transition strength is

    g(j) = √[(2j+1)(2j+2) / ((2J₀+1)(2J₀+2))].

We keep only these resonant terms. The constant-strength control uses g = 1 but keeps the required shifts in j. The mismatch control adds −δK to the evolution generator inside the constrained space, with δ = 2. This term commutes with C. It changes the oscillation frequency without changing the definition of the allowed basis.

**Physical status.** This is a phenomenological generator of evolution inside a selected constrained subspace. It is not a derivation of a nonlinear Einstein interaction, a full perturbed cosmological solution or a demonstration that the tensor and radiation couplings are realized in nature. The geometry step, common frequency, mode selection, normalization and preparation are choices. We impose no Boltzmann preference on memory values.

The main example sets J₀ = 12,000. Even 36 excited two-level tensor modes carry at most 216/24,000.5, below 1% of the background energy. This ratio is a diagnostic alone. The J₀ = 300 and 10 runs test sensitivity and are less credible as small perturbations. Dimensionless times are in units of the inverse reference coupling.

## 3 · From a hidden pattern to a readable answer

We let the interaction prepare the memory for time τ. For a fair input of 0 the writer leaves it alone, and for 1 it complements all nine memory bits and compensates j by 8(9−2K). Only the final bits are read. The majority vote guesses 1 when five or more ones appear. A calibrated decoder instead compares the probability of each pattern and its complement. Because the model is invariant under cell permutations the Hamming weight suffices.

At τ = π/2 with the shared geometry and J₀ = 12,000:

| Initial active field pattern | Probability of a zero per bit | Usual vote correct | Best decoder correct |
| --- | ---: | ---: | ---: |
| Even | 62.497% | 78.332% | 78.332% |
| Independent, two levels | 50.000% | 50.000% | 50.000% |
| Odd | 37.503% | 21.667% | 78.333% |

Reversing the initial correlation can reverse the direction of the bias. A decoder that knows the odd preparation can reverse its vote. All of these numbers concern one stored binary answer, not a record of a sequence of past events.

### Exact two-level result

A binary triplet with all single and pair distributions uniform must have probabilities

    P(r,f,g) = [1 + c (−1)^(r+f+g)] / 8,   −1 ≤ c ≤ 1.

This follows by expanding its distribution in products of binary signs. Uniform single and pair marginals set all first- and second-order coefficients to zero. Only the triple product remains. With a fair independent memory the populations of the two connected states differ by c/8. Constant transition strength gives

    P(M = 0 at τ) = 1/2 + (c/8) sin² τ.

The independent uniform preparation is invariant even for the geometry-dependent interaction. In the finite physical label space its density matrix is I/2⁶³. Every unitary on that space leaves it unchanged. For c = 1, τ = π/2 gives 5/8. With constant transition strength the induced map in the physical label basis factorizes into independent cells. The correct majority probability is

    Σ from k = 5 to 9 of binom(9,k) (5/8)^k (3/8)^(9−k) = 0.7833819836378098.

This also bounds the usual even-preparation vote in the shared two-level model at any time. A cell that starts at M = 1 can become zero only if the active triplet is 000. Thus at most the initially zero cells and the initially convertible ones can vote zero. Independently for each cell the probability of belonging to that set is 5/8. The bound concerns the specified coupling and vote.

### Where did the order come from?

Each conditioned triplet starts with two bits of entropy instead of three. With two such triplets per cell, the nine-cell state has 45 bits of von Neumann entropy out of a possible 63. Only nine of the 18 bits of initial deficit are in active triplets. The reference groups are isolated. These preparations have ample initial information despite all individual bits appearing random.

At full transfer for c = 1 and constant strength the evolution permutes label probabilities. The active triplet probabilities are 1/8 each for 000 and 111, and 1/4 each for 011, 101 and 110. In the physical label description, the one-cell memory and active field entropy balance is

| Quantity in bits | Start | At π/2 |
| --- | ---: | ---: |
| Memory entropy | 1 | 0.954434 |
| Active triplet entropy | 2 | 2.25 |
| Joint entropy | 3 | 3 |
| Mutual information | 0 | 0.204434 |

The memory loses 0.410094 bits of entropy across nine cells. The active fields gain 2.25 bits, and their mutual information with the memory grows by 1.839906 bits. These are conditional physical labels after eliminating the redundant geometry index. At intermediate times the entropy of measured strings need not equal the entropy of the joint state. Unitary evolution keeps the joint von Neumann entropy constant.

## 4 · Removing the two-level restriction

A real bosonic mode can gain a second excitation. Restore the ladder factors √(n+1) for creation and √n for annihilation. The allowed pairs now connect |1,n⟩ and |0,n+(1,1,1)⟩ for occupation vector n. In a single cell these are disjoint doublets. At constant geometry coupling

    P₀(τ) = 1/2 + (1/2) E[sin²(τ√∏ᵢ(nᵢ+1)) − sin²(τ√∏ᵢ nᵢ)].

The expectation uses the initial field distribution. For the broader input, independent occupation weights are 2^(−n−1) per mode reweighted by 1 + c(−1)^(number of occupied modes). This retains the same single- and pair-mode marginals across c. Each mode is still empty half the time. The geometric law is an assumed preparation.

The following values come from the **one-cell** calculation with the geometry-dependent coupling at J₀ = 12,000. All entries are probabilities of zero before writing at π/2.

| Field model | Even | Independent | Odd |
| --- | ---: | ---: | ---: |
| Two levels, one cell | 62.500% | 50.000% | 37.500% |
| Bosons initially at zero or one | 62.501% | 67.652% | 72.803% |
| Bosons with geometric occupations | 79.130% | 72.228% | 65.325% |

The odd-pattern reversal is not robust to extra occupation levels. The bosonic independent case is also no longer a uniform state on the accessible space. Initially empty higher levels or rapidly decreasing populations provide additional resources. For constant coupling the long-time average zero probability in either bosonic preparation is 1/2 + [1−P(all three occupied)]/4. This is an average of oscillations, not permanent relaxation.

The interactive boson voting curves use nine independent copies with constant coupling. The separate geometry-dependent boson check is for one cell. It would be incorrect to treat those one-cell results as an exact simulation of nine bosonic cells with a common variable coupling.

## 5 · Reproduction and validation

Use Python 3, NumPy, SciPy and Matplotlib. Node is optional for testing the offline lab.

    export OPENBLAS_NUM_THREADS=1
    python model.py
    python bath.py > bath.txt
    python ladder_check.py
    python checks.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- model.py groups initial strings by their convertible cells r, initial K and field count L. Each active cell starts at the same end of its doublet. The symmetric chain h = 0,…,r has adjacent matrix elements √[(h+1)(r−h)] times the geometry factor for the corresponding lower level. The other sites cannot move. This yields the full measured count distribution without a 2⁶³ matrix. dynamics.csv and summary.csv contain these results. The peak column searches the 201 nonnegative sampled times.
- checks.py verifies all one- and two-slot probabilities and equality of initial geometry distributions, checks a 128-dimensional single-cell unitary and independently propagates three cells in a sparse 4,096-dimensional active basis. The maximum discrepancy in the three-cell probabilities was below 7 × 10⁻¹⁶. The finite bosonic matrix test agreed within 4 × 10⁻¹⁶.
- bath.py produces bosons.csv. ladder_check.py includes the reference fields and geometry factors for one cell in one-cell.csv. With geometric inputs, discarding occupations above 36 omits at most 12 × 2⁻³⁷ probability for two triplets by a union bound. Extending to 42 changed the reported one-cell probabilities by less than 10⁻⁹.
- check.js exercised all 8,421 lab settings and four buttons in a mock document. The chart was inspected. Live browser layout was not tested.

## What remains open

This model transfers existing statistical order to the memory. It gives the same measured probabilities at opposite times because the starting label mixture is diagonal and the interaction generator is real. It explains neither the origin of the correlations nor a preferred direction of time. The most important next test is whether a coupling derived from a specified field action can produce a comparable transfer without a hand-selected resonance or an imposed parity pattern.

Background sources include [Lemos on the closed radiation oscillator](https://arxiv.org/abs/gr-qc/9511082) and [Allen on tensor harmonics](https://arxiv.org/abs/gr-qc/9411023). [Micadei and colleagues](https://arxiv.org/abs/1711.03323) studied correlations as a resource in a different spin experiment. [Brunner and colleagues](https://arxiv.org/abs/1106.2138) discuss resonant exchanges in thermal machines. None of these works establishes this cosmological coupling. The calculations and numerical results above belong to this project.
