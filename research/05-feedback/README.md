# Cosmic Origins · Can growth prevent the fourth release?

**The fourth release usually occurs too early for a delayed brake.** A continuous change to the encounter rate can reduce fourth releases. It also reduces third releases. In this model the two effects mostly offset one another.

Open **feedback-lab.html** in a browser to compare the same random inputs under five rules at seven interaction strengths. The number of releases is measured at u = 14, with later checks at 20. Each history starts with nine compact directions, one oppositely wound pair on each. A release is the removal of a pair. Growth of its radius takes time.

![Paired comparison of feedback rules](fourth-release.png)

## Main measurement

At interaction strength a = 0.6, the baseline produces 4,108 histories with at least four releases out of 12,000. Of those, 4,047 reach the fourth before even one radius doubles. In 4,088 the fourth arrives before all three previously released radii have doubled. At the fourth event the median of the largest radius is 1.101 times its starting size. The median third-largest radius is 1.021 times its starting size. These are approximate event times from a fixed-step integration.

A rule that changes nothing until one radius doubles could prevent at most 61 of these fourth releases in this particular sample. If it waits for three radii to double, that falls to 20. This reasoning assumes irreversible pair loss and the same random inputs up to the trigger. It says nothing about a mechanism that acts earlier.

| Encounter rule | At least 3 | Exactly 3 | At least 4 | Exactly 3 radii more than doubled |
|---|---:|---:|---:|---:|
| Baseline | 61.73% | 27.49% | 34.23% | 26.31% |
| Fixed positions, width 0.3 | 60.22% | 29.19% | 31.03% | 27.56% |
| Redrawn positions, width 0.3 | 61.61% | 27.91% | 33.70% | 26.13% |
| Suppression only, width 0.3 | 38.28% | 27.00% | 11.28% | 26.39% |

The identity P(K = 3) = P(K ≥ 3) − P(K ≥ 4) explains why a strong reduction of fourth releases need not select three. Under the normalized fixed-position rule at width 0.3 the change in P(K = 3) is +1.70 percentage points with a paired standard error of 0.46 points. This estimates random sampling error only. The table uses rounded percentages. These numbers are model outputs, not measured odds of the universe having three spatial dimensions.

## Background and assumptions

The previous nine-axis simplified string gas model is retained. Its gravity equations were adapted from [Easther et al., Eqs. 5–7 and 27](https://arxiv.org/pdf/hep-th/0409121). [Greene, Kabat and Marnerides](https://arxiv.org/pdf/0908.0955) study impact parameters for dilute wound strings and explain why averaging is appropriate outside that regime. Their [follow-up on anisotropic expansion](https://arxiv.org/pdf/1212.2115#page=3) motivates testing whether larger directions suppress interactions on smaller ones. The kernels below are phenomenological sensitivity tests. They are not a derivation of the string scattering amplitude. The literature's assumptions about dilution and long strings are particularly uncertain here, since directions still carrying winding stay at the initial unit radius.

Use string-frame units with initial radii one and zero initial velocities. Define xᵢ = ln Rᵢ and u as the decrease in the shifted dilaton from its initial value. Put pᵢ = dxᵢ/du, D = 1 − Σpᵢ², B = E/D, where E is total comoving energy. A pending direction has energy 4 and pressure times volume zero. Its winding tension is balanced by momentum. On release the pair energy goes to momentum, giving Eᵢ = Pᵢ = 4 exp(−xᵢ). Energy stays continuous. No inverse production is included.

    xᵢ′ = pᵢ
    pᵢ′ = D(Pᵢ/E − pᵢ)/2
    B′ = −B Σpᵢ²
    h₀(u) = 2a exp(−u/2)/√B

The prime denotes d/du. The last line is the baseline hazard per pending direction per unit u. The strength a combines the starting string coupling and an uncalibrated constant multiplier. It is varied as a sensitivity parameter. For k released directions, 4(9−k) ≤ E ≤ B ≤ 36. The baseline has no extra pressureless energy. The small number of particles and exact initial balance are strong simplifications.

## Added geometric feedback

For pending pair i and axis j draw an independent absolute comoving separation bᵢⱼ uniformly in [0,1]. Set βⱼ = (Rⱼ² − 1)/σ². The subtraction measures extra separation relative to the starting state. The diagonal term for a pending direction is zero because it still has Rᵢ = 1. For a normalized fixed-position rule use

    hᵢ = h₀ × exp(−Σⱼ βⱼ bᵢⱼ²) / ∏ⱼ Z(βⱼ)
    Z(β) = ∫₀¹ exp(−β b²) db = √π erf(√β)/(2√β), with Z(0) = 1.

Averaging this factor over fresh independent separations at fixed radii gives one. This avoids automatically adding another mean volume penalty. With fixed separations, the positions among survivors cease to be uniform. The remixed rule redraws once per integer u, an arbitrary choice. The suppression-only rule drops the denominator. This adds an extra loss relative to the baseline, so its stronger suppression could double-count dilution. No interaction rule checks how many directions have been released.

The previous 31.9% bound assumed the baseline rate. It does not constrain these immediate feedback laws. For example, suppression only at a = 1 gave 34.62% exactly three releases. Immediate feedback changes the assumptions of that earlier bound.

## A separate bound for any delayed attenuation

Here consider a different class of changes. The background and pair energy rules above must hold. Before any radius doubles, all pending hazards equal h₀. After the first doubling each hazard may be multiplied by any factor between zero and one, including complete shutdown. The modifier may depend on past history. Releases are still one-at-a-time stochastic events with the specified conditional hazards. The bound below does not apply to the immediate Gaussian laws.

### Step 1. A minimum growth time

Until the fourth release at least six directions remain wound. For a released direction i, Pᵢ/E ≤ Pᵢ/(24 + Pᵢ) ≤ 1/7. Since pᵢ starts at zero and cannot cross 1/7, pᵢ′ ≤ (1/7 − pᵢ)/2. Therefore

    xᵢ(u) ≤ [u − 2 + 2 exp(−u/2)] / 7.

Take u* = 2 ln 25. The right side there is about 0.6454, below ln 2. Equivalently exp(48/25) > 625/128, verified by the first four Taylor terms in delayed.py. Through u* the process up to and including the fourth release is unchanged. The fourth may happen earlier, in which case the count already exceeds three.

### Step 2. Bound the count by two ordinary binomial processes

For a > 0 change time to z = a[1 − exp(−u/2)]. Then z* = 24a/25 and the entire future ends at z = a. Before any reduction, the total hazard at count k is 4(9−k)/√B. Hence

    2(9−k)/3 ≤ 4(9−k)/√B ≤ 2√(9−k) ≤ (18−k)/3.

The fast upper rate still holds after any attenuation. The lower rate is only needed through the fourth release or z*, whichever occurs first. Comparing waiting times using the same independent unit exponential thresholds gives the following tail bounds. A process with 18 independent clocks of rate 1/3 runs at least as fast up to the third event. A process with 9 independent clocks of rate 2/3 runs no faster through the fourth before z*.

    P(K∞ = 3) ≤ P[Bin(18,1−exp(−a/3)) ≥ 3]
                 − P[Bin(9,1−exp(−16a/25)) ≥ 4].

The zero-strength case has no events. In particular, this inequality remains valid even when every interaction is switched off at the first doubling.

### Step 3. Certify all strengths at once

Put t = exp(−a/75) in [0,1]. The two binomial failure probabilities are t²⁵ and t⁴⁸ respectively. The bound is the slow probability of at most three events minus the fast probability of at most two. Both terms are increasing functions of t. For each of 10,000 subintervals, take the slow term at the right endpoint and subtract the fast term at the left. Integer arithmetic yields a uniform upper bound below 0.353. This is a conservative bound on eventual releases in this delayed class, not an estimate of the true maximum.

## Numerical checks

The solver uses nine independent exponential thresholds and an explicit midpoint integration with events rounded to the nearest step boundary. It records radii at the midpoint of the step containing the fourth event. It shares 12,000 threshold vectors across conditions, from NumPy seed 310729, and uses seed 9137 for the separation variables. This creates paired comparisons. It does not provide 35 independent samples of the underlying universe.

At a = 0.6 and fixed width 0.3 the exactly-three result changed from 29.19% at step 0.05 to 29.31% at 0.0125. Extending the endpoint from 14 to 20 at step 0.05 gave 29.23%. The first 120 histories were separately integrated by locating events with an adaptive solver and evolving B independently. All three step sizes agreed on the number released for every one of those histories. The largest absolute radius difference relative to the adaptive solution fell from 0.00778 to 0.00068. These checks support the numerical implementation. The physical assumptions remain speculative.

### Reproduce

Use Python 3, NumPy, SciPy, Matplotlib and a C++17 compiler with OpenMP on Linux. In the extracted directory run `OMP_NUM_THREADS=5 python experiment.py`, `python independent.py`, `python delayed.py`, `python plot.py`, `python build.py` and `node check.js`. The web page is self-contained. The C++ library is rebuilt locally. The files comparison.csv and checks.csv include all distributions and convergence settings. The other text logs record sample runs.

The next physical issue is whether inverse creation or other early string interactions allow repeated winding before radii appreciably separate. Introducing a hand-coded rule to stop precisely at three would simply put the desired answer into the equations.
