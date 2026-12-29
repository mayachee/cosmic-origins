# Cosmic Origins 20 · Does recording select a direction of time?

**No unique direction follows from recording in this experiment.** A memory prepared blank at a chosen time develops useful correlations on either side of that time. Those correlations can later weaken. Reversing an imposed initial motion reverses the asymmetry of the record. A closed, reversible device is enough to show why a good record alone cannot select a universal future.

![Readout accuracy compared at opposite readings](memory-arrow.png)

Open **arrow-lab.html** offline. Choose one memory, then nine at varied rates. Try the initially expanding and contracting cases at the end points. The plotted values come from the supplied runs.

## What question is this answering?

This takes up question 6 in the supplied QUESTIONS.md. Step 19 assumed a prepared record. Here the readout starts blank and an interaction writes it while the quantum volume evolves. We test the direction in which correlations develop. We still assume the dust clock, three spatial dimensions, positive curvature and a finite volume at clock zero. The matter label is conserved, so the device records which matter state is present. It does not store a sequence of changing events. These runs cannot explain why a special blank state exists, establish a cosmic bounce, identify dark matter or settle whether time itself emerges.

## 1 · A symmetry argument that needs no simulation

Use a time-independent real Hamiltonian in the position, matter-label and memory readout basis. Write K for complex conjugation in that basis. A real initial state is invariant under K. Consequently

    K exp(−iHt/h) K = exp(+iHt/h)
    Ψ(−t) = K Ψ(t).

The same argument applies to a real density matrix. Every real projector Π gives the same probability on both sides because ‖ΠΨ(−t)‖² = ‖ΠΨ(t)‖². Joint readout and label projectors are real. Thus the entire joint probability table, its guessing accuracy and its mutual information are even in time. This holds for any number of such memories. A time-dependent interaction would need the corresponding reversal symmetry.

A measurement sensitive to imaginary phases can distinguish states at opposite clock readings. Velocity also changes sign. The theorem concerns the symmetry of the record quality. It does not say the two full states are identical, or rule out a local direction away from a specially prepared state. The symmetry alone does not imply monotonic growth. Entropy of the entire pure state stays zero. The displayed bits measure correlations between classical readouts, not thermodynamic entropy production.

## 2 · The joint physical model

Keep Step 19's flat dx ordering, x = √(V/Vref), p = −ih ∂ₓ, h = 0.0005, λ = 1.25. In scaled dust time, i h ∂ₜΨ = HΨ. In the unregulated region choose

    H = −p²/2 + λx² − 3x^(2/3) + (S + μ)/(2x²) + (h/x²) S Σⱼ gⱼ Xⱼ.

S has eigenvalues 0 and 1 representing low and high squared momentum of a free scalar in a two-sector truncation. X swaps memory states zero and one. Each memory is a two-level system with a real readout basis. The coupling is a phenomenological choice. The common positive contribution μ = 0.04 is chosen here and differs from the default in Step 19. It keeps the memory plus interaction coefficient μ ± 2h Σg positive in the tested volume-dependent cases. No lower bound on the physical cost of writing is assumed. These are dimensionless parameters.

Geometry starts with amplitude proportional to exp[−(x−1)²/(4σ²) − iv(x−1)/h], with σ = 0.0127. Because dx/dt = −p, v is the initial mean velocity of x up to negligible grid effects. Take v = 0 unless stated. Matter begins in an equal superposition of the two labels. All memories start in their zero state except for the matched mixed control. No external pulse, reset or measurement drives the evolution.

The low sector leaves the memory unchanged. In the high sector with one memory, diagonalizing X gives two normalized geometry packets b and c with effective squared momenta 1 + μ ± 2hg. Set C = ⟨c|b⟩. The probability of reading one given the high label is q = (1 − Re C)/2. Reading one triggers a guess of high, otherwise we guess low. With equal priors,

    A = (1 + q)/2
    I = H₂(q/2) − H₂(q)/2,

where H₂ is binary entropy in bits. The best possible single-memory label discrimination, allowing a basis adapted to the known time, is 1/2 + |1−C|/4 by the trace distance of the two conditional states. We report the fixed readout so the rule works without knowing the time sign. For a constant coupling h g S X independent of x, the exact answer is A = 1/2 + sin²(gt)/2. For g = π it reaches perfect accuracy at t = 1/2 and returns to chance at t = 1. The computed constant-coupling samples match this formula to better than 10⁻¹⁰.

### What changes for nine memories?

The low sector always gives nine zeros. For the high sector, let ω = Σⱼ gⱼ εⱼ with each εⱼ = ±1 an X eigenvalue. Group strings of equal ω using their fractions wω among the 512 possible strings. Evolve a normalized packet uω under effective coefficient 1 + μ + 2hω. Projecting all memories onto zero gives a coherent sum, so

    P(all zero | high) = ‖Σω wω uω‖²
    A = 1 − P(all zero | high)/2.

We guess high if any bit is one. The code combines amplitudes before taking the norm. It never assumes that the memories remain independent after interacting with the same volume. This is a joint test. The result does not imply that every individual memory contains a full copy.

## 3 · Results and controls

For one writer g = π, accuracy starts at 50%, reaches 99.8389% at both sampled readings ±0.48, then falls to 69.3350% at ±0.70. At +0.48 the fixed decision carries about 0.9843 bits. At ±0.70 the nine varied memories reach 99.9935%.

| Configuration | Range of sampled positive times above 99% | Accuracy at +0.70 |
| --- | --- | ---: |
| Single | 0.44–0.51 | 69.335% |
| Nine each at π | 0.21–0.68 | 98.137% |
| Nine varied | 0.19–0.70 | 99.993% |
| Nine varied with matched sum of squared rates | 0.56–0.70 | 99.966% |
| Nine varied with matched sum of absolute rates | None | 77.779% |

All ranges use 0.01 steps and stop at 0.70. Each is mirrored for negative times. The varied rates are π times (0.5, 1, 1.5) repeated three times. Their sum is 9π. Divide all by 9 to match the maximum possible coupling magnitude of one writer. Divide by √10.5 to match the interaction variance in the initial blank register at fixed x and high label. These are different comparisons. The stronger unscaled network shows no general theorem that adding memories helps at a fixed resource cost.

**Directed preparation.** At v = +0.05 the accuracies are 75.436% at +0.70 and 62.924% at −0.70. Flipping v reverses them. The gap is 12.512 percentage points. Complex conjugation maps v to −v, so A(t,v) = A(−t,−v). This is a direction introduced in the starting state. It need not persist.

**Energy and recording.** Turning the interaction off leaves the blank pointer at chance. More decisively, replace the blank pointer with the completely mixed state I/2 while keeping H unchanged. Its X populations are identical to those of the pure blank. The two preparations therefore have the same total energy distribution, since H is block diagonal in X. All geometry-only histories have identical interference matrices for the same reason. The mixed pointer stays I/2 conditional on either label, so no local pointer measurement can distinguish the labels. Information can still reside in correlations with other systems. The geometry feels the interaction energy in both cases. The availability of a local record does not independently determine geometry in this model.

**Multiple clock readings.** For each binary sequence of motion signs or sizes at 0.50, 0.60 and 0.70, evolve and project successively, retaining unnormalized vectors ψᵢ. The history matrix is Dᵢⱼ = ⟨ψⱼ|ψᵢ⟩. The sum of absolute off-diagonal entries bounds the absolute interference error for any union. For motion it is 5.81 × 10⁻⁹ with writing and 5.70 × 10⁻⁹ with writing disabled. For size it is about 0.00035 in each case. The pure blank and mixed pointer matrices agree to 10⁻¹⁵ in the independent sector check. This does not establish irreversible decoherence.

## 4 · Reproduction

Use Python 3.12 with NumPy, SciPy and Matplotlib. Node is optional for testing the interface.

    export OPENBLAS_NUM_THREADS=1
    python arrow.py
    python many.py > registers.txt
    python verify.py > verification.txt
    python visual.py
    node check.js

- geometry.py is the Step 19 solver. Symmetric split steps evolve on 8,192 midpoint samples, 0 < x < 2, time step 0.001. The potential is smoothly continued outside |x−1| = 0.63. This finite approximation says nothing about x = 0 or the exact dust energy sign projection. Both time directions are evolved independently.
- samples.csv and summary.csv describe one-memory runs. For the mixed control the real, imag and coherence fields encode zero readout Bloch components. Its geometry values follow the exact equivalence above. The summary peak for a disabled writer is arbitrary at floating-point precision. registers.csv gives all multi-memory trials and the one-memory cross-check. The accuracy curve uses exact sampled values, joined by line segments.
- verify.py evolves the readout basis directly, including both inputs for the mixed control. Largest discrepancy below 1.5 × 10⁻¹³. Doubling grid size, halving step and moving the regulator changed single-memory accuracies by less than 1.5 × 10⁻⁷. The refined varied-register trial uses 12,288 points and half step, changing accuracy by less than 2.6 × 10⁻⁸. These are sensitivity checks, not certified continuum error bounds.
- histories.csv uses all_small and all_large for sequences entirely below or above x = 1. In motion rows they denote p ≥ 0 and p < 0 respectively. Sharp projections create larger tails than unprojected evolution. Internal single-time expand shares the zero bin equally. check.js verifies all 1,704 combinations in a mock document. Browser rendering was not tested.

## 5 · Where to go next

The conserved label never changes. A more demanding experiment would write two successive, changing signals into independent memories and ask whether the order can be inferred without putting a time direction into a switching schedule. A robust explanation must also account for the special state that makes memories ready to record.

Background reading includes [Mlodinow and Brun on memories and the thermodynamic arrow](https://arxiv.org/abs/1310.1095), [Hartle on time-neutral quantum mechanics](https://arxiv.org/abs/1301.2844), [arrows in bouncing cosmologies](https://arxiv.org/abs/1104.1733) and [Husain and Pawłowski on dust time](https://arxiv.org/abs/1306.4995). These motivate the questions. The model choices and numbers in this folder come from the supplied code.
