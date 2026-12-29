# Cosmic Origins 29 · Can reversible laws select a direction for records?

**In this closed, finite model, the equilibrium ensemble gives no preferred direction.** A special condition in the middle of a history produces reliable records on both sides. From either side the records point back toward the special time. A system can also look random one bit at a time while having substantial order hidden in correlations.

![Recording scores and information accounting](two-arrows.png)

Open **arrows-lab.html** offline. Choose **Equilibrium**, then **Hidden order** and **Reflect time**. The two readings compare a single snapshot of memory with signals crossing the gate earlier and later. The graph displays expected accuracy across possible histories. Each bit is scored once in each relevant window.

## 1 · The symmetry result

Let U be a bijection of a finite state space and Θ an involution reversing motion, with Θ U Θ = U⁻¹. Let the probability distribution μ at the reference time be invariant under Θ. If x is a possible state there, so is Θx with the same weight. At time t the reflected history has state

    Uᵗ Θx = Θ U⁻ᵗ x.

Take any score A on a history window centered at time zero that changes sign on reversal. An example is agreement with earlier signals minus agreement with later signals, with the observation rule also reversed. Pairing histories gives

    Pr(A ≥ a) = Pr(A ≤ −a) for a > 0,     E[A] = 0.

In a stationary ensemble this holds around every time. Without stationarity the mean scores centered at t and −t have opposite signs. The same argument works after conditioning on a reversal-invariant event at zero. Picking only histories with good earlier records would already distinguish the two directions.

This result excludes a statistical preference for an externally labeled direction under the stated assumptions. It allows individual histories to display strong asymmetries and even two subpopulations with opposite arrows. For example E[A] = 0 need not imply E[|A|] = 0. Reversibility by itself imposes no symmetry on the distribution of states. A time-asymmetric ensemble or an unbounded system without a normalizable uniform equilibrium needs a separate analysis.

## 2 · A closed model with changing signals

Step 28 used an external radiation process driving a hydrogen atom. Its joint dynamics violated detailed balance. To remove that assumption, this test uses a finite reversible information model. It contains no stochastic driving, expansion, gravity, measurement reset or external writing schedule. It is an idealized circuit with a discrete step parameter. It is not a derivation of time itself.

Two rings meet at one gate. For a test window of K signal crossings, let L = 2K.

- The first ring has 2L independent fair signal bits. The second has L memory pairs (X,Y).
- Each ring translates one cell per step with its own constant velocity +1 or −1, chosen independently and uniformly. A signal and a memory pair cross the gate in each step.
- At each crossing set X ← X XOR S, leaving Y and the crossing signal S unchanged. XOR means to flip X only when S is 1. Apply the operation before translating the rings. The seam lies between their last and first positions.
- Read a memory pair as R = X XOR Y. It reads zero when the bits match. The decoder has access to the pair and its crossing index. It cannot inspect the signal bit to make its guess.

Reversing both velocities while keeping the ring contents at the same positions implements Θ. The next crossing under reversed motion encounters the same cells that just crossed. The gate is its own inverse. Thus Θ U Θ = U⁻¹. After 2L steps both rings have returned to their positions. After a further 2L every flip has been repeated and U^(4L) is the identity. The plots use only the first K steps in each direction. There is no permanent record guaranteed by this finite device.

## 3 · A preparation that looks random

At the reference time let X be fair. Let Y = X XOR E with an independent error E that equals zero with probability p. Use independent pairs and independent fair signals. Then Pr(00) = Pr(11) = p/2, while Pr(01) = Pr(10) = (1−p)/2. Both bits are individually fair for every p.

At equilibrium p = 1/2, all states of the two rings and velocities are equiprobable. The permutation preserves this distribution exactly. The specified memory contains no statistical information about the signal ring. That claim concerns these separate registers and this readout, not all observables of every equilibrium system.

At p = 0.95 a pair usually agrees at the reference time. A single subsequent crossing produces R = S XOR E. The probability of guessing the signal is exactly p. Applying the inverse map once gives the identical relation on the opposite side of the reference time.

The reference time is a conditioning surface, not a physical command to reset every memory during its history. No causal message is sent into the past. Negative times in the experiment are the earlier states compatible with the imposed condition.

## 4 · Two directions, measured separately

At each time t inspect the K memory pairs from the preceding K crossings and the K pairs for the upcoming K crossings. The scores use the memory contents **now**. For |t| ≤ K, each comparison involves a distinct slot in its own window. For t ≥ 0 exactly t of the preceding slots have interacted since the reference condition. The others guess at chance. For t ≤ 0 the upcoming slots play the reflected role. Hence

    Earlier accuracy = 1/2 + (p−1/2) max(t,0)/K
    Later accuracy   = 1/2 + (p−1/2) max(−t,0)/K.

| Time, K = 32 | Earlier at p = 0.95 | Later at p = 0.95 | Either at equilibrium |
| ---: | ---: | ---: | ---: |
| −32 | 50% | 95% | 50% |
| −16 | 50% | 72.5% | 50% |
| 0 | 50% | 50% | 50% |
| +16 | 72.5% | 50% | 50% |
| +32 | 95% | 50% | 50% |

A single time label distinguishes earlier and later here. An observer using the direction of record accumulation to name their own future could assign opposite time coordinates to the two sides.

## 5 · Account for every bit of order

Measure information in bits using binary entropy h₂(p) = −p log₂ p − (1−p) log₂(1−p). Each initial pair has joint entropy 1+h₂(p), so it is short of its maximum by b = 1−h₂(p) bits. A crossing with a new fair signal makes its pair uniform while creating b bits of mutual information between the pair and that signal. Independent slots add. For |t| ≤ K, conditioning on the known ring velocities,

    Order left within unused pairs = (L−|t|) b
    Mutual information in signal records = |t| b
    Total deficit from maximum = L b.

The joint fine-grained Shannon entropy stays constant. The memory subsystem entropy rises away from the special time as correlations move to other degrees of freedom. This does not calculate the thermodynamic entropy of spacetime.

For p = 0.95, b ≈ 0.713603 bits. After 32 steps the record contains 22.8353 bits of information about 32 signals. The original 64 pairs had 45.6706 bits of order. Looking only at individual bits would have missed all of it.

**A more general bound.** Suppose K independent fair signals S remain in a finite register, M is the separate memory and B is the remainder. Include all degrees of freedom with a product state space. If the dynamics is a permutation, the initial entropy deficit Δ below the maximum is conserved. At any time,

    Δ ≥ H(S) + H(M) − H(S,M) = I(S;M).

This follows by bounding the joint entropy by H(S,M) + log₂|B| and the marginal entropies by their maxima. If guesses made from M have mean bit error e ≤ 1/2, the entropy of each error bit is h₂(e_i). The errors and guesses determine S. Subadditivity and concavity give H(S|M) ≤ Σ h₂(e_i) ≤ K h₂(e). Consequently

    Δ ≥ K [1−h₂(e)].

For 95% mean accuracy on 32 independent bits that requires at least 22.8353 bits of initial order in this setting. The bound assumes the original signal register is preserved, no omitted source supplies information, and accuracy refers to the full ensemble. A single lucky match does not meet those assumptions about accuracy. The result is an information bound, not a universal energy or cosmological entropy bound.

## 6 · Could a fluctuation look like an arrow?

At a fixed equilibrium snapshot the two K-crossing windows use disjoint memory slots and signal bits. Each count is an independent binomial variable with K trials and probability 1/2. In a direction specified before inspecting the state,

    Pr(at least 29 matches out of 32) = [1 + 32 + 496 + 4960] / 2³²
                                    = 5489 / 4294967296
                                    ≈ 1.27801 × 10⁻⁶.

That is about one in 782,468 independent trials. The chance for either specified direction is the same. With q equal to that probability, earlier-only and later-only pass with probability q(1−q) each. At the prepared endpoint with p = 0.95 the favored direction passes about 92.62% of trials. Its mean per-bit accuracy is 95%. These are distinct statistics.

A direct identity explains a lucky apparent record. Undoing the preceding K crossings flips the relevant X bits back. Every signal match now corresponds to an agreeing pair K steps earlier. Conditioning on unusually good matches therefore selects histories with unusually well-aligned pairs on that side. The reverse statement holds for future matches. The code checks this for every enumerated state. Repeated overlapping windows on a periodic orbit are dependent. The quoted rates cannot be converted into a waiting time or a probability for our universe.

## 7 · Reproduce and extend

Run in this directory with Python 3. Only the chart needs NumPy and Matplotlib. Node.js is optional for the lab checks.

    python arrows.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

The verifier enumerates 1,024 states at K = 1 and 262,144 at K = 2, including all velocity choices. It checks the inverse map, reversal, crossing identity, independent equilibrium counts and exact rational expectations at p = 19/20. Twelve larger-ring trajectories test recurrence. The HTML script was checked against 25,551 parameter rows in a simulated document. The static graph was inspected visually. Live browser layout was not verified.

The physical next question is whether an unconfined, self-gravitating system can produce directional records on its own. A useful experiment would track the size and clustering of a freely evolving system alongside the accuracy of a separate memory. A minimum in size or a rise in a clustering measure alone does not establish record formation.

### Research context

- [Mlodinow and Brun, On the Relation between the Psychological and Thermodynamic Arrows of Time](https://arxiv.org/abs/1310.1095) discusses robustness and preparation of memories.
- [Goldstein, Tumulka and Zanghì, Is the Hypothesis About a Low Entropy Initial State of the Universe Necessary for Explaining the Arrow of Time?](https://arxiv.org/abs/1602.05601) discusses two-sided typical behavior and cosmological models.
- [Barbour, Koslowski and Mercati, Identification of a gravitational arrow of time](https://arxiv.org/abs/1409.0917) studies a different, unconfined Newtonian gravitational setting.

The finite ring calculation is an illustrative construction for this project. It does not decide between general cosmological proposals.
