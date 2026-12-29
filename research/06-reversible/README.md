# Cosmic Origins 06 · Why three can persist without being restored

**Question.** If strings can both wind and unwind, does gravity drive the system back to three expanding directions after a fourth one opens?

**Answer in this model.** At late times even the probability of passing from four to three approaches zero. The reaction rates fall so quickly that each history eventually keeps its own count. This rules out sustained restoration by these reactions. It leaves open an early preference for some counts, and other models can behave differently.

Open **reversible-lab.html** offline. The two panels let you explore recorded experiments. The second control changes the strength only for the unperturbed simulations.

![Paired return test](return-test.png)

## The experiment

Imagine nine circular directions. A string wrapped around a circle resists stretching it. A winding pair can disappear, releasing that direction. We also let a pair re-form if enough energy is available. A free direction can take a long time to grow. The count at a particular instant is the number without winding, regardless of size.

We simulated 12,000 histories per interaction strength. All nine directions start wound. At strength a = 0.8, a winding pair re-formed at least once in 31.575% of histories. Exactly three directions ended free in 3,194 histories (26.62%). At a = 0.6, 0.8 and 1.0 the most frequent counts were respectively two, three and four. This is a sensitivity scan with common random numbers. There is no measured value of a or prior over a here.

For each time below, select histories with three directions free. Compare their final count with the count obtained by forcing one additional pair to disappear at that instant. The modification changes the winding number by one pair and conserves energy. It is a finite intervention, not a test of infinitesimal linear stability. Use the first energetically eligible wound direction in label order. All selected histories permitted an intervention. Continue using matched random numbers. Each row is a separate experiment at a = 0.8.

| Clock u | Eligible | End at 3, untreated | End at 3, fourth freed | End at 4, fourth freed |
|---:|---:|---:|---:|---:|
| 2 | 2,738 | 910 | 122 | 1,068 |
| 4 | 3,252 | 2,092 | 73 | 2,213 |
| 6 | 3,215 | 2,738 | 29 | 2,791 |
| 10 | 3,196 | 3,120 | 4 | 3,125 |
| 14 | 3,195 | 3,187 | 0 | 3,190 |

These figures record the final state. A brief visit to three followed by another change would not count as a final return. The 3,195 histories selected at u = 14 differ from the 3,194 ending at three across the entire sample. Histories can enter and leave that group.

## Assumptions and dynamics

We use the homogeneous string-frame dilaton gravity equations of [Easther, Greene, Jackson and Kabat, equations 5–7](https://arxiv.org/pdf/hep-th/0409121). Equation 27 motivates our averaged winding rate. The reaction states, energy reservoir, acceptance rule, parameters and experiments are modeling choices in this exercise. [Greene, Kabat and Marnerides](https://arxiv.org/pdf/0908.0955) discuss how a distinct impact-parameter treatment and different gas regimes change dimensional selection. Here we use averaged contact throughout, so this is a separate branch from the impact-parameter experiment.

In string units with α′ = 1, let xᵢ = ln Rᵢ, shifted dilaton φ = 2Φ − Σxᵢ and model clock u = φ₀ − φ on the decreasing branch. A prime denotes differentiation with respect to u. The clock is dimensionless. Each of nine circles has one of two states.

| State | Contents | Comoving energy Eᵢ | Pressure times volume Pᵢ |
|---|---|---|---|
| W | one winding pair and one momentum pair | 2Rᵢ + 2/Rᵢ | 2/Rᵢ − 2Rᵢ |
| U | two momentum pairs | 4/Rᵢ | 4/Rᵢ |

A pressureless reservoir Q ≥ 0 stays constant between jumps. Define E = Q + ΣEᵢ, pᵢ = xᵢ′, D = 1 − Σpᵢ² > 0 and B = E/D. Initially Rᵢ = 1, pᵢ = 0, Q = 4 and B₀ = 40 in the main runs. The reduced equations are

    xᵢ′ = pᵢ
    pᵢ′ = (Pᵢ/B − D pᵢ)/2
    E′ = −Σ Pᵢ pᵢ
    B′ = −B Σpᵢ².

The last identity follows by differentiating B = E/D. Thus E ≤ B ≤ B₀. A flip U → W costs Δ = 2(R − 1/R). The reverse costs −Δ. For a signed cost d, update Q to Q − d. Reject if this would be negative. Positions and velocities do not jump, so E and B are continuous across every allowed change.

Per direction, the jump hazard per unit u is

    h = 2a exp(−u/2) R² A / √B
    A = min(1, Ω(Q − d)/Ω(Q))  for allowed changes, otherwise 0.
    Ω(Q) = exp(Q/T),    T = 0.12.

T is an assumed energy scale. A separate control uses Ω(Q) = Q^(4/T), whose logarithmic slope agrees at Q = 4. Downhill and zero-cost moves are accepted, including at Q = 0. Other controls disable inverse reactions or replace R² by 1. This coarse gas has a single pair cap and no additional sector degeneracies. We have no microscopic derivation of the reservoir or normalization of the scattering rate.

### Check 1 · Equilibrium if the geometry is held fixed

At the same radii, velocities, total energy and clock reading, each allowed pair of states has the same proposal factor both ways. Multiplying the rate by the initial weight gives the proposal factor times min(Ω(Q), Ω(Q − d)) in either direction. This is detailed balance. At Rᵢ = 1 all 512 winding configurations have equal energy and weight. The stationary ensemble has probability C(9,3)/512 = 84/512 ≈ 16.41% of three free directions. Its modes are four and five. This calculation concerns a fixed geometry in the reversible model. Instantaneous balance does not imply that an evolving system reaches that ensemble.

### Check 2 · Why the reactions eventually stop

For the exponential law and T ≤ 2, a U → W transition has R²A ≤ 1. This is immediate for R ≤ 1. For R > 1, Δ = 4 sinh(ln R) ≥ 4 ln R, so R² exp(−Δ/T) ≤ 1. For the power law use (1 − Δ/Q)^(4/T) ≤ exp(−4Δ/(TQ)) for an allowed positive cost. The tested power-law case has TQ/4 ≤ TB₀/4 = 1.2. These conditions matter if changing parameters.

Any enabled flip has a W state on one side, which costs at least 4. Therefore B ≥ 4 at such a flip. The combined creation hazard is bounded by 9a exp(−u/2). For the W → U reactions, Σ_W Rᵢ² ≤ (Σ_W Rᵢ)² ≤ B²/4, so the combined release hazard is at most a exp(−u/2) B₀^(3/2)/2. The constant-prefactor control obeys the same bounds since the number wound is at most B/4 whenever a wound pair exists. Integrating gives

    remaining integrated total hazard ≤ 2a [9 + B₀^(3/2)/2] exp(−u/2).

This deterministic envelope is integrable over the full future. The expected total number of spontaneous flips is finite, hence there are almost surely only finitely many. The late reaction pattern freezes. This argument applies to finite constant a and the specified laws, regardless of the simulation step size.

### Check 3 · A tighter bound on recovery

After the fourth release, any path that ever reaches three must cross from four free directions to three. Just after that transition six are wound, giving B ≥ 6 × 4 = 24. B is unchanged by the transition. Just before it there are four possible directions that could re-form a winding pair. Thus the instantaneous rate of such crossings is at most 8a exp(−u/2)/√24, even allowing excursions to five or more. The chance of at least one crossing is at most the expected count of crossings. Integrate from the intervention time u₀ onward to obtain

    P(end at three | forced to four at u₀)
        ≤ P(ever reach three after the intervention)
        ≤ min(1, 16a exp(−u₀/2)/√24).

At a = 0.8 and u₀ = 14 the ceiling is 0.00238256, or about 0.2383%. This is an analytical upper bound under the model assumptions. Zero observed recoveries cannot establish zero probability.

### Why count permanently free directions?

After the last flip, any W radius is bounded by B₀/2. For U, positive pressure makes pᵢ positive eventually and prevents it crossing back through zero. Indeed if pᵢ were to remain nonpositive then Rᵢ would be bounded above and pᵢ′ bounded below by a positive constant. If Rᵢ remained bounded above even with pᵢ ≥ 0, then Pᵢ ≥ Pmin > 0 would imply pᵢ′ ≥ Pmin/(2B₀) − pᵢ/2 and sustained growth, a contradiction. Hence permanently free directions grow without bound if the equations continue indefinitely. The clock extends to arbitrarily large u since s = −dφ/dt obeys −s² ≤ ds/dt ≤ −s²/2. A bounded radius need not be microscopic by an observational criterion.

### Scope and next test

We have ruled out persistent late restoration by this particular reaction law. We have not established why our universe has three large spatial dimensions. One way to go further is to derive rates from a model with a potential that stabilizes the ordinary dilaton Φ, keeping its distinction from the shifted φ. Recompute the time-integrated creation rate there. Its divergence would remove this particular obstruction, but would still leave the task of demonstrating a preference for three without imposing it.

## Reproduce

Use Linux with GNU C++17, OpenMP, Python 3, NumPy, SciPy and Matplotlib. Node.js is optional for the interface test. From this directory run in sequence

    OMP_NUM_THREADS=6 python experiment.py > run.txt
    OMP_NUM_THREADS=6 python pulse.py > pulse.txt
    OMP_NUM_THREADS=4 python check.py > checks.txt
    python plot.py
    python build.py
    node check.js

The programs compile the provided C++ files locally. Random draws use GNU standard library distributions with mt19937_64 and seeds 711301 + history index, with a separate 123645 offset for position noise. Other standard libraries may produce different draws. The main calculation uses midpoint integration with approximate event times within each step and exponential integrated-rate thresholds. At or after u = 14 the calculation stops when the remaining threshold exceeds the tail bound, with a safety cutoff at 50. All reported scans passed the tail test. This check concerns the future of the numerical state and does not certify zero discretization error. Avoid changing the rate law or energy scales without revisiting the bound in gas.cpp.

- **strengths.csv** contains each histogram. The field any_return measures whether any pair ever re-formed. The field three_doubled_at14 counts the share with exactly three radii above 2 at that clock reading.
- **sensitivity.csv** changes the law, reservoir, initial radii or energy scale. **seeds.csv** varies the initial number free. **convergence.csv** refines the step at a = 1.
- **interventions.csv** gives the paired outcomes at steps 0.05 and 0.025. At u = 14, the finer grid gave zero returns out of 3,194. The eligible groups can differ slightly between numerical resolutions.
- **check.py** uses SciPy DOP853 with event location and evolves B independently. In 72 unforced paths at a = 0.8 it agreed on final free counts and re-formation counts at all three step sizes. The maximum absolute constraint residual was about 2.02 × 10⁻¹⁰. This is a numerical cross-check of the same equations.
