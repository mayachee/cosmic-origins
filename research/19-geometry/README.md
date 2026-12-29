# Cosmic Origins 19 · Can a quantum volume develop distinguishable histories?

**Yes, for the chosen state and a finite interval.** One packet for the size of space becomes correlated with two different matter states. At a clock reading of +0.70 one component is expanding and the other is contracting with very little ambiguity. Their average volume is almost unchanged. The two components are present in one reversible quantum state. We have no prediction for which one an observer should experience.

![Probability density of relative volume through the chosen turning region](volume-histories.png)

Open **geometry-lab.html** offline. Try equal weights, then replace the source with its average before evolution. Compare the shapes at +0.70. Select low momentum only and reverse the clock to distinguish size from motion.

## What changed since Step 18?

The previous calculation tracked records of an internal sign and tested their effect on a separate classical geometry. Here the volume itself is quantum and evolves jointly with matter. To make that calculation tractable, we assume a closed, homogeneous and isotropic space with three spatial dimensions. We replace the previous many-field catalogue and pointer with a free scalar and an optional already prepared memory. The memory's energy gravitates. We have yet to model the writing interaction in this quantum geometry. No spatial ripples, flux selection or dimensional emergence are included.

## Mechanics and conventions

In model units with 8πG = 1 and fiducial factors absorbed, take a positive-curvature FLRW reduction with scale factor a, cosmological term λ, massless scalar φ and dust clock T. Choose a clock orientation with constraint

    p_T + H = 0
    H = −p_a²/(12a) − 3a + λa³ + p_φ²/(2a³).

Use x = a^(3/2) = √(V/Vref), with canonical momentum P = 2p_a/(3√a). Then the kinetic term is −3P²/16. With c = √(3/8), t = cT, p = cP and h = cℏ, the rescaled equations use [x,p] = ih. The scalar can be written with coordinate cφ and momentum p_φ. Choose a flat dx inner product and the simple second derivative ordering. For scalar squared momentum s and optional memory squared momentum μ, evolve

    i h ∂ₜ ψ = Hₛ ψ
    Hₛ = −p²/2 + λx² − 3x^(2/3) + (s+μ)/(2x²),    p = −ih ∂ₓ.

The signs matter. The gravitational kinetic term is negative, so for the corresponding classical trajectory

    dx/dt = −p
    d²x/dt² = 2λx − 2x^(−1/3) − (s+μ)/x³.

At x = 1 with p = 0, λ = 1.25, the acceleration is 0.50 − s − μ. Opposite initial accelerations require s_low + μ < 0.50 < s_high + μ. This is a local result at the packet center. A finite wave packet has a spread in both x and p. Its expansion probability changes continuously across that threshold. We deliberately chose s = 0 and 1 on opposite sides. Two states differing only by the sign of the scalar momentum would have identical potentials and would never separate from identical starting geometry. This follows directly from uniqueness of the regulated unitary evolution.

### State preparation

Take h = 0.0005, σ = 0.0127. At t = 0 each sector starts with the same real, normalized amplitude proportional to exp[−(x−1)²/(4σ²)], weighted by √w. Its mean relative volume is 1 + σ². The default matter state is an equal superposition of the s = 0 and 1 eigenstates. One realization uses a periodic scalar with momentum spacing 0.2, period 2πh/0.2 and real cosine modes, including the constant mode. The seven-component test uses momenta 0.2n, n = 0,…,6 with weights proportional to (2−δₙ₀) exp[−(0.2n/0.5)²/2]. The mean-source control uses a single effective potential with s = 0.5.

All matter labels are conserved. The geometry becomes entangled with matter through the component-dependent phases and forces. Its entropy is calculated from the eigenvalues of the Gram matrix of weighted geometry packets. It rises from zero to about one bit for the baseline. This interpretation assumes a pure initial joint state. An incoherent mixture with the same sector weights gives identical statistics for geometry alone, even at multiple times. Seeing two volume peaks would provide no evidence of coherence by itself.

## What the calculation shows

| Matter component at +0.70 | Mean V/Vref | Mean dx/dt |
| --- | ---: | ---: |
| s = 0 | 1.298271 | +0.446607 |
| s = 1 | 0.707743 | −0.585658 |

The combined mean is 1.003007. Guessing the low-momentum label when V exceeds Vref and the high label otherwise succeeds 99.9944% of the time in this state. Averaging the source before evolution yields a single broadened peak with mean 1.000743. Changing the weights to 80% and 20% gives about 80% expansion at +0.70. Varying λ to 0.95 or 1.60 instead gives about 1.22% or 98.59% expansion. Equal odds come from the inputs.

### Does a recorded difference imply opposite motion?

Model the memory as a second free scalar. Its normalized sine and cosine modes of the same nonzero momentum magnitude √μ are orthogonal and have the same energy μ/(2x²). Assign one to each original label before the simulation starts. For instance use a periodic coordinate of period 2πh/√μ in each memory trial. Both records remain perfectly readable in this idealization. Their common contribution to the Hamiltonian is included by adding μ to both s values. The energy does not distinguish the records. An uncorrelated memory with the same energy would exert the same force. These examples test the gravitational effect of stored energy, with no claim of a universal recording cost.

| μ | Expanding at +0.50 | Expanding given low scalar momentum |
| ---: | ---: | ---: |
| 0, no memory | 50.00% | ≈100% |
| 0.36 | 48.38% | 96.75% |
| 0.50 | 24.95% | 49.90% |
| 0.64 | 2.37% | 4.73% |

The extra field can remove the opposite motion while leaving the matter records intact. The lab limits these runs to |t| ≤ 0.50. At +0.70 the heaviest run has about 0.9% of its probability in the outer diagnostic region. Its later raw data are supplied only for boundary diagnostics. At +0.50 or earlier the maximum sampled tail is below 4 × 10⁻²⁴. Changing the regulator onset, doubling the grid and halving the step changes these expansion fractions by less than 2 × 10⁻⁸ in absolute units.

## Histories, interference and reversal

For each sequence h of binary answers, evolve from the prepared state to the first reading, project, evolve to the next reading and repeat. Keep the resulting unnormalized vector ψ_h. Each family tests either size (0 for x < 1 and 1 for x > 1) or motion (0 for p ≥ 0 and 1 for p < 0). The grid has no point exactly at x = 1. Single-time motion displays share the zero momentum bin equally. History tests assign it to nonexpansion so the projectors stay orthogonal.

    D(h,k) = ⟨ψ_k | ψ_h⟩
    I = Σ_{h≠k} |D(h,k)|.

For any subset A, expanding ‖Σ_A ψ_h‖² and applying the triangle inequality bounds its difference from Σ_A D(h,h) by I. The last column below is the actual largest absolute difference across all 256 subsets, including the empty set. Small absolute errors need not imply small relative errors for rare events.

| Readings | Test | I | Maximum difference |
| --- | --- | ---: | ---: |
| 0.05, 0.15, 0.25 | Size | 0.325 | 0.0574 |
| 0.05, 0.15, 0.25 | Motion | 0.0189 | 0.00561 |
| 0.50, 0.60, 0.70 | Size | 0.000696 | 0.000241 |
| 0.50, 0.60, 0.70 | Motion | 4.62 × 10⁻⁸ | 1.44 × 10⁻⁸ |

For the late motion test the weights of always expanding and always nonexpanding are each about 0.50. The sum of weights for changing direction is 1.70 × 10⁻⁸. The same test with the mean source has I ≈ 0.256, and the seven-state case has I ≈ 0.0115. Treat weights as approximately additive only where interference is sufficiently small for the question asked. These are sampled times. They do not establish continuous, permanent separation.

All starting wave functions and potentials are real, so Ψ(−t) = Ψ(t)*. The volume distribution is even in t and the velocity reverses. At −0.50 and +0.50 the two opposite-sign motion sequences carry about half the weight each, with I ≈ 1.82 × 10⁻⁸. One resembles contraction then expansion, the other expansion then contraction. This is a finite turning region prepared near a nonzero volume. It supplies no evidence for a universal bounce, the absence of singularities, an arrow of time or a unique observed outcome. The dust clock is an assumption.

## Reproduce and audit

Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17 and Matplotlib 3.10.8. Node 24 is used for the offline logic test. Run in this directory.

    export OPENBLAS_NUM_THREADS=1
    python experiment.py
    python checks.py > tests.txt
    python memory.py
    python visual.py
    node check.js

- geometry.py uses a symmetric potential–kinetic–potential split with periodic FFTs on 8,192 midpoint samples over 0 < x < 2 and a step of 0.001. The potential is continued smoothly outside |x−1| = 0.63. This is a finite numerical approximation away from zero. It cannot specify boundary conditions at zero volume.
- trajectory.csv and cases.csv report the baseline trajectory and controls. The baseline maximum sampled norm error is 1.75 × 10⁻¹³ or less, energy drift below 2.53 × 10⁻⁷ and outer probability below 8.44 × 10⁻¹⁵ for |x−1| > 0.58. Forward and backward evolution restores the initial vector to within 1.81 × 10⁻¹³ in norm.
- histories.csv and decoherence.csv give history diagnostics and the baseline complex matrices. In motion rows all_small and all_large mean always nonexpanding and always expanding. Sharp projections create tails. The early size family reaches about 0.003 in the outer diagnostic region. Read those results approximately. convergence.csv includes changing the box, grid, step and packet. Refining both grid and step changes either final conditional volume by less than 2 × 10⁻⁷. tests.txt compares a fourth-order composition and estimates initial energy signs. No exact projection onto H < 0 was applied. For the regulated initial sectors, the one-sided variance bound Var(H)/(Var(H)+⟨H⟩²) puts weight on H ≥ 0 below 2.7 × 10⁻⁵ each. A strict positive-dust-energy restriction would need a separate treatment.
- memory-test.csv contains the two resolutions at +0.50. The three longer memory trajectories are diagnostic. frames.json stores binned densities in x. The lab converts them to relative-volume density using 1/(2x). Its readouts use the full grid. check.js exercises all 1,431 interactive settings in a mock document. Visual browser layout was not tested.

## Research background and the next decisive test

[Husain and Pawłowski, Dust time in quantum cosmology](https://arxiv.org/abs/1306.4995) motivates the clock. [Craig and Singh, Consistent Probabilities in Wheeler-DeWitt Quantum Cosmology](https://arxiv.org/abs/1006.3837) motivates the histories calculation. Their flat scalar-clock model differs from this closed dust-clock example. The numerical results here belong to this project.

The next test is to start a memory blank and let a specified interaction write the records during the joint evolution. Compare the same system with the interaction disabled and with matched stored energy. Measure both record distinguishability and motion-history interference. That would separate effects of the act of recording from those of having additional gravitating matter.
