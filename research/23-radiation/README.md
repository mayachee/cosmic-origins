# Cosmic Origins 23 · Does gravity choose the initial state?

**The energy constraint in this model does not choose a unique probability distribution.** Two preparations with the same allowed states and the same distribution of radiation and gravitational waves can give 50% and 99.07% accuracy on one memory task. The difference is whether the preparation suppresses the energy carried by memory ones.

![Accuracy under two initial weighting rules](energy-and-memory.png)

Open **radiation-lab.html** offline. The first panel uses the exact formula below. The second compares finite energy ranges. The scores are probabilities inside this model. No measurement of cosmic entropy, initial conditions or the direction of time is reported.

## 1 · From Step 22 to a larger system

As in Step 22, use a closed conformal-time radiation background with zero cosmological constant and positive gravitational oscillator magnitude E_j = 2j + c, j = 0,1,… . The half-line oscillator has c = 1/2 for Neumann and 3/2 for Dirichlet. There are nine memory bits. A string with k ones costs 16k, keeping the eight-level spacing of the last test.

Replace the 96 discrete background bits with an effective continuous radiation energy R ≥ 0. Add linear transverse, traceless spatial metric perturbations on a unit three-sphere. For a classical radiation background a ∝ sin η and no anisotropic stress, each amplitude obeys

    hₙ″ + 2(a′/a)hₙ′ + (n²−1) hₙ = 0.
    uₙ = a hₙ   ⇒   uₙ″ + n² uₙ = 0,   n ≥ 3.

This follows from a″/a = −1 away from the endpoints. There are two tensor polarizations and angular labels ℓ = 2,…,n−1 with 2ℓ+1 values each. Thus gₙ = 2(n²−4) real oscillators per frequency. Assign normal-ordered excitation energy F = Σ n Nₙᵣ, with occupation Nₙᵣ ≥ 0 for mode r in shell n. Their multiplicity D(F) obeys

    Σ D(F) z^F = ∏_{n≥3} (1−z^n)^(−gₙ).

We use the separable, effective balance

    R + F + 16k − E_j = 0.

We assume additive conformal energies and omit zero-point shifts. The tensor frequencies come from a classical radiation solution. This is not a derivation of the full gravity-plus-perturbation Hamiltonian on a quantum background. It omits nonlinearities, scalar fluctuations and self-consistent backreaction. The wave sector tracks excitation counts, without solving for a spatial realization. An energy fraction cut is a diagnostic, not a proof of small metric fluctuations.

## 2 · The counting measure is a choice

For the radiation sector choose density ρ(R) dR and apply a delta function for the displayed energy balance. Integration over R evaluates ρ at the remaining energy with unit Jacobian. The input variable R is continuous. The exact constraint samples a discrete set of R values. This is an effective density prescription, not a microscopic derivation of a continuum spectrum on compact space.

We test three densities. The constant and R³ cases are controls. The photon-like case uses only the leading thermodynamic entropy of a two-polarization gas on volume 2π², in natural units. From R = (2π⁴/15) T⁴ and S = 4R/(3T), use

    ρ(R) = exp[A R^(3/4)],     A = (4/3)(2π⁴/15)^(1/4).

This neglects prefactors, finite-volume corrections and the low-energy failure of the continuum approximation. It is a separate radiation species from the gravitational waves.

Write m = j − 8k. Then B_m = 2m+c = R+F. A negative m is impossible for either c. For cap η in {0, 0.01, 0.1, 1}, define the background weight

    W_m = Σ_{F=0}^{floor(η B_m)} D(F) ρ(B_m−F).

The 1% case restricts wave excitation energy to at most 1% of radiation plus wave energy. It is an assumed restriction. At η = 0 the tensor sector is in its vacuum. Unrestricted waves can make the background approximation inconsistent. For example, in the photon-like Neumann background with m ≤ 4096 and no cap, the weighted mean of F/B is about 48.7%. For the 1% cap it is 0.964%. Do not interpret the former as a reliable gravitational prediction.

All three densities give W_m bounded below away from zero for large m, already from F = 0. Consequently Σ W_m diverges. An equally weighted, unrestricted probability distribution in this prescription does not exist. More information about preparation is necessary.

## 3 · Exact test with no upper energy wall

For β > 0 and 0 ≤ λ ≤ 1 give each string and background level weight

    W_m exp[−β (B_m + 16λk)].

At λ = 1 this penalizes the full positive energy E_j. At λ = 0 it penalizes only the background. The signed constraint itself is zero throughout. Neither rule follows from exponentiating that zero. β is a chosen inverse energy scale, not a measured cosmic temperature. The sums converge because W_m grows subexponentially, as proved below.

The weight factorizes into a function of m and a function of k. Summing over all backgrounds cancels the same normalizing factor. Each bit independently begins at one with probability

    p = 1 / (1 + exp(16 β λ)).

In particular, the two choices give **identical marginal distributions of R and the tensor excitations** at fixed β, spectrum and cap. The distribution of j differs because j = m + 8k. This is an explicit counterexample to determining the readiness of the memory from these background statistics alone.

As before, the independent input bit has equal prior odds. To store 0 we do nothing. To store 1 we complement all bits and send j to m + 8(9−k), preserving the constraint and leaving R and F unchanged. This permutation is reversible. The energy preference applies to preparation only. The readout sees the nine final bits alone. With p ≤ 1/2 a majority vote is optimal. Its success and the probability of a blank register are

    A = Σ_{k=0}^4 binom(9,k) p^k (1−p)^(9−k),    P_blank = (1−p)^9.

| β | Including memory energy | Excluding memory energy |
| ---: | ---: | ---: |
| 0.01 | 59.740% | 50% |
| 0.04 | 83.620% | 50% |
| 0.08 | 97.218% | 50% |
| 0.10 | 99.074% | 50% |

At λ = 1 the 99% accuracy threshold is β ≈ 0.09867517. Only about 18.50% of registers are then completely blank. As β decreases toward zero both rules tend to chance. The proof uses a commensurate energy gap, a separable constraint and a cap independent of k at fixed m. It need not survive couplings that break this structure.

## 4 · A hard cutoff can look like a physical prediction

Let Z_J = Σ_{m=0}^J W_m, with Z_J = 0 for J < 0. A limit on j gives weight binom(9,k) Z_(J−8k). A limit on m instead gives binom(9,k) Z_J. Thus the second rule gives exactly 50% for every J without a size filter. In the first, a one removes the eight highest background levels available to the register. Those levels can contain a large fraction of the weight.

For J = 4096, c = 1/2 and no size filter, these are calculated values.

| Radiation density | Maximum F/B | Limit on j | Limit on m |
| --- | ---: | ---: | ---: |
| Constant | 0 | 50.121% | 50% |
| Constant | 1% | 56.348% | 50% |
| R³ | 1% | 56.744% | 50% |
| Photon approximation | 0 | 99.998970% | 50% |
| Photon approximation | 1% | 99.999034% | 50% |

The main result does not require excited gravitational waves. A high score at a large but finite J does not by itself show convergence. For the photon-like **vacuum tensor control only**, the direct sums give

| J | Accuracy with upper limit on j |
| ---: | ---: |
| 4,096 | 99.998970% |
| 65,536 | 99.062% |
| 1,048,576 | 88.792% |
| 16,777,216 | 73.022% |

### What can be proved as the wall moves?

For every s > 0 the tensor product at z = exp(−s) is finite because gₙ grows quadratically and Σ n² exp(−s n) converges. Hence D(F) ≤ C_s exp(sF). Each radiation density likewise satisfies ρ(R) ≤ C′_s exp(sR). Summing at most B_m+1 terms gives log Z_J = o(J) by taking s arbitrarily small.

Set h = 72, the maximum shift. For J ≥ h define d_J = log Z_J − log Z_(J−h) ≥ 0. The sum of d_J up to N telescopes to at most h log(Z_N/Z_0) = o(N). For any ε > 0 the fraction of J with d_J > ε therefore tends to zero. For all other J every ratio Z_(J−8k)/Z_J lies between exp(−ε) and 1. The normalized memory distribution approaches the fair binomial in **natural density**. In particular any ordinary limiting accuracy must be 50%. This rules out a persistent positive advantage for all sufficiently large cutoffs. It does not prove pointwise convergence for every sequence of cutoffs when waves are excited.

With F = 0 the three densities have adjacent-weight ratio W_(m−1)/W_m → 1. For any fixed number h of terminal terms, the fraction of Z_J they contain tends to zero by comparing them with the last M terms for arbitrary fixed M > h and then taking M large. Here convergence to 50% is pointwise.

## 5 · Repeat the small-size test

To compare with Step 22, reweight each allowed initial state by f_j(Q) = ∫₀^Q |ψ_(2j+b)(q)|² dq for half-line oscillator waves, with b = 0 or 1 and c = b+1/2. This is one conditional preparation with a specified size measurement. It couples m and k. It is not a time history. The probability of the best readout given the conditional weights p_k is Σ_{k=0}^4 max(p_k,p_(9−k)). At J = 4096 in the 1% photon example with Neumann boundary and a limit on m, this gives 50.071% for Q = 0.08 and 50.011% for Q = 1. The previous step's bounds were for a different finite matter ensemble. We do not transfer those bounds or the factorization theorem to size-conditioned samples.

## 6 · Checks and files

Use Python 3, NumPy, SciPy, mpmath and Matplotlib. Node is optional for testing the HTML.

    export OPENBLAS_NUM_THREADS=1
    python tensor.py
    python experiment.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- tensor.py expands the generating function by integer recurrence F D(F) = Σ_{s=1}^F D(F−s) Σ_{n|s} n gₙ. The saved logcounts.npy covers F through 8448. Frequencies beyond the accessible energy cannot contribute. The vacuum control for larger J needs no coefficients beyond F = 0.
- cutoffs.csv contains 576 combinations of density, wave cap, boundary, size test and energy limit. curves.csv follows the Neumann cutoff scan without size selection. The wave fraction there is averaged under the background limit. gaps.csv tests other even bit costs. smooth.csv tests the exponential preparation. large-cutoffs.csv isolates the photon-like no-excitation control.
- verify.py independently expands tensor shells through F = 180 by counting occupations. The main 1% comparison needs F at most 83. A 55-decimal calculation summing directly over j confirms the 99.999034% versus 50% result. Independent quadrature tests the size factors. Tiny differences near 100% reflect rounding.
- The offline lab was exercised in a mock document for 576 selections, 200 slider values and three buttons. The chart was visually inspected. Live browser layout was not verified.

## 7 · What remains unresolved

This tests a possible source of readiness for **one** record. It cannot decide the initial entropy of the actual universe. The exact cancellation depends on being able to shift the geometric level without changing the environment. A decisive follow-up is to introduce a specific interaction that changes the wave spectrum with geometry, derive the physical measure for that system and check whether a bias remains without an imposed penalty on memory energy. The present reversible writer does not choose an arrow of time.

Background reading includes [Lemos on radiation cosmology](https://arxiv.org/abs/gr-qc/9511082), [Allen on tensor harmonics of the three-sphere, equations 2.5–2.7](https://arxiv.org/abs/gr-qc/9411023), [tensor propagation in positive curvature](https://www.sciencedirect.com/science/article/abs/pii/S2212686415000023), and [statistical physics notes on blackbody radiation](https://www.roe.ac.uk/japwww/teaching/statphys/statp_2324.pdf). The preparation rules, memory experiment, cutoff arguments and numbers are project calculations.
