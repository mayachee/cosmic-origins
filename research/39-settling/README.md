# Cosmic Origins 39 · Can the field stop switching on its own?

**Yes for a single region over a finite interval. Agreement across the whole tree is much harder.** In the middle example half of individual paths cross zero for the last time by 9.57 e-folds. The model starts separating the paths at 2.29 e-folds. At the chosen drift strength the probability that all final cells agree, counting either sign, is below 3 in 10 million in this tree model.

![Last zero of an individual trajectory](field-settling.png)

A field on a hill between two valleys is pushed away from the hilltop, while random kicks can push it back. We ask about the last time it crosses the hilltop before inflation ends. This is a retrospective definition. The noise never switches off. The curves all reach 100% at the end simply because no time remains in the calculation. A sign describes which kind of excess a later decay could favor. No baryons are counted here.

## 1 · Dynamical replacement for Step 38's chosen stopping time

Use an approximately constant H = 0.49516 GeV and the expansion history of Steps 37–38. Time N counts e-folds, so lengths multiply by exp(N). Total time is T = 46.558319. All paths share a single realization until s₀ = 2.292156. Then eight daughters inherit the same field value and receive independent random increments. Each lineage splits again every ln 2 e-folds. The thermal phase after T is excluded.

Assume a light spectator field S, initially zero, with a cold double-well potential

    V(S) = λ (S² − f²)² / 4.
    dS = −V′(S) dN / (3H²) + H dW / (2π).

W is Brownian motion with increment variance dN. In noise units X = 2πS/H, L = 2πf/H, and α = λf²/(3H²),

    dX = α X (1 − X²/L²) dN + dW.

The cold minima are at ±L. We chose α = 0.05 and varied their distance, adjusting λ accordingly. These parameters have not been measured. H is a reference scale and the exact geometry near the start of the closed example is approximated. The drift and noise equation is the leading light-spectator approximation from [Hardwick and collaborators, Eq. 1.1](https://arxiv.org/pdf/1701.06473#page=5). The independent daughter assumption draws on the [stochastic tree approach](https://arxiv.org/abs/2501.05371). The branching schedule, parameters and estimates are illustrative choices for this exercise.

## 2 · Local persistence

Define F(s) as the probability of no zero after time s through T along one randomly selected path. For a positive starting value, let h(x,t) be the probability of avoiding zero for another t e-folds. It solves the backward equation

    ∂ₜ h = ½ ∂ₓₓ h + α x (1 − x²/L²) ∂ₓ h
    h(0,t) = 0,    h(x,0) = 1 for x > 0.

Average h(|X_s|, T−s) using the forward law of |X_s| reflected at zero. This yields F(s). An independent identity is F(s) = E[sign(X_s) sign(X_T)]. If a path touches zero, the future from the first hit has symmetric signs and contributes zero in expectation. If it never touches, the product is one. Endpoint sign agreement alone would overcount paths that cross twice.

| L | f in GeV | F at separation | Median last zero | 90th percentile |
|---:|---:|---:|---:|---:|
| 4 | 0.315 | 12.9% | 26.63 | 45.57 |
| 8 | 0.630 | 25.6% | 9.57 | 40.83 |
| 16 | 1.261 | 29.2% | 7.27 | 35.52 |

All times are e-folds since the start. The middle example has λ ≈ 0.00925, since λ = 12π²α/L². The probability of keeping the original sign differs from the probability of landing in the preferred well or staying near its bottom.

## 3 · Can we make local settling arbitrarily early by moving the minima?

Compare with the exactly solvable linear process dY = αY dN + dW. On the positive half-line its outward drift is at least as large as the double-well drift at every x. Couple both processes to the same noise up to the first zero. The linear process starting at the same positive value cannot reach zero first. The same comparison holds for the reflected magnitudes starting at zero. To see it, drive the two reflected equations with one Brownian path. Where the nonlinear magnitude exceeds the linear one, only the linear reflection can push upward, and the drift difference is at most α times their positive difference. The positive difference thus stays zero by Grönwall's inequality. The cubic drift confines the process at large field values.

Since survival increases with starting magnitude, linear survival averaged over the linear process gives an upper bound for all L. Rescaling Y by exp(−αN) gives Brownian motion at time τ(N) = [1 − exp(−2αN)]/(2α), or N for α = 0. By the Brownian last-zero law,

    F(s) ≤ (2/π) arcsin √[τ(s)/τ(T)].

The ceiling at separation is 30.06% for α = 0.05. Reaching 50% by separation would require at least α ≈ 0.1512. The mass squared at a minimum would then be 6α H² ≈ 0.907 H² or more. This is outside a comfortably light-field regime. It is a warning against extrapolating the approximation. Even the α = 0.05 example has 0.30 H² at the minima and larger curvature in the tails. Results are for the specified stochastic equation, without a claim of high-precision microscopic accuracy.

## 4 · A bound on agreement in the full branching model

Choose the ninth split at s = s₀ + 8 ln 2. Follow one descendant picked in advance from each of n = 8⁹ = 134,217,728 daughter cells through the remaining t = T−s. All cells agreeing implies agreement of this subset. Let p(x,t) be the chance of finishing positive from x. Conditional on the history through the split, future noise on the selected paths is independent. The ancestor values Xᵢ can be highly correlated and siblings can have identical starting values. By the arithmetic–geometric mean inequality,

    P(all positive) ≤ E[∏ᵢ p(Xᵢ,t)] ≤ E[Σᵢ p(Xᵢ,t)ⁿ/n] = E[p(X_s,t)ⁿ].

All paths have the same marginal law at s. No independence of the ancestors was used. For x ≥ 0, reflection at the first zero gives p(x,t) = [1 + h(x,t)]/2, and p(−x,t) = 1 − p(x,t). By symmetry the bound for either sign is the average of pⁿ + (1−p)ⁿ over positive magnitudes. This expression increases with p for p ≥ 1/2. The comparison in section 3 can therefore replace both the starting magnitude and subsequent survival by their linear counterparts. The resulting normal integral is

    P(global agreement) ≤ 2 E[Φ(β Z)ⁿ]
    β² = [exp(2αs) − 1] / [1 − exp(−2αt)],    Z standard normal.

Φ is the standard normal CDF. Take β² = s/t for zero drift. For α = 0.05, β ≈ 1.10223. Numerical integration yields 2.6152 × 10⁻⁷ for this upper envelope. Stepwise upper and lower sums with a finer grid bracket the envelope between 2.6134 and 2.6170 × 10⁻⁷ in floating-point arithmetic. The bracket is for the bound only. The actual probability can be much smaller.

For a conservative value, the upper sum uses the right endpoint on every positive bin, all of the normal tail past 20, and at most 2⁻ⁿ for the doubled negative half. Rounding upward gives less than 3 × 10⁻⁷. Since β increases with α ≥ 0 and the symmetric integrand increases with β, that ceiling applies also to slower nonnegative drift at the same split schedule. The proof assumes the equation itself remains valid throughout, identical coefficients, zero initial displacement, and independent noise after separation.

The observation target is particularly strict. A universe with a net positive baryon excess could still have small opposite-sign pockets that later disappear. This calculation cannot exclude that history. Under sign reversal every all-positive history has an equally probable all-negative partner. Neither the double well nor inflation alone selects matter.

## 5 · Checks and reproduction

Run in this directory with Python 3, NumPy, SciPy and Matplotlib.

```sh
python field.py > results.txt
python verify.py > checks.txt
python plot.py
```

The solver evolves a one-dimensional diffusion with a reflecting outer edge at X = 32. The test halves the grid and time steps, moves the boundary to 36 and checks the free-diffusion limit. A separate 50,000-path Euler simulation checks the individual sign correlation. The rare global bound comes from the inequality and Gaussian integral, not from counting failed simulation trials. See [checks](checks.txt), [persistence](persistence.csv), [envelopes](bounds.csv) and [results](results.txt).

A further test would let the field acquire a larger mass during inflation and follow both the field and its velocity, using fluctuations appropriate to that mass. A viable mechanism would have to explain the transition timing and survive reheating without inserting a preferred sign by hand.
