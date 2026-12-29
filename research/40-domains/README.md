# Cosmic Origins 40 · Can a changing mass preserve one vacuum?

**Yes in a finite classical model, under conditions that can be checked from its energy.** A changing mass also preserves regions that disagree. The calculation does not predict a preference for matter, a universal transition time, or the probability that our observable universe has one sign.

![Central slices from three random realizations](vacuum-regions.png)

Each disk is a central slice of the same comoving sphere as it expands. Dark colors indicate a small field. Gold and pink indicate opposite signs. The field is a proposed source of a later decay bias. The labels follow the negative-field convention in Step 36. The graph does not count actual particles. From top to bottom the example seeds are 40002, 40001 and 40004.

## 1 · What changed since Step 39?

Step 39 assumed a light field with fixed wells, additive noise on every branch and independent new fluctuations after regions separated. Its all-branches probability bound does not apply here. This test evolves linear quantum modes, then a band-limited classical field with velocity and spatial gradients. It introduces no independent kicks after that transition. It resolves a finite sphere, so a uniform result here is a much weaker criterion than agreement on every arbitrarily small scale.

Use a spectator field S and a rolling field χ in a constant-H background. The mechanism is inspired by hybrid inflation, but the spectator transition here does not end inflation. Use a scale factor a = exp(N), where N counts e-folds from the beginning of this model and H = 0.49516 GeV. Adopt Step 37's reference horizon exit at N = 2.29216 and the end of inflation at N = 46.5583. This constant-H approximation neglects early curvature.

    V = V_background + mχ² χ²/2 + (g² χ² − M²) S²/2 + λ S⁴/4
    χ″ + 3χ′ + (mχ²/H²) χ = 0
    χ = χ₀ exp(−βN),     mχ²/H² = β(3−β).

Primes mean d/dN. Take only the slowly decaying solution for χ and neglect S feedback on χ, gravity and temperature. Define μ = M/H, r = gχ₀/M and d(N) = 1 − r² exp(−2βN). The origin's mass squared is −M²d. When it turns negative, two minima appear at S = ±M√(d/λ), and the mass squared about each minimum grows as 2M²d.

    N_split = ln(r)/β,       ∂N_split / ∂ln(r) = 1/β.

This predicts a transition conditional on the initial ratio. Conversely choosing r = exp(β N_split) can produce any desired positive split time. A model of χ₀, g and M is needed to turn this into a timing prediction. The exact symmetry S → −S pairs every solution with one of opposite sign.

## 2 · How the quantum fluctuations are treated

Use μ = 8, β = 0.25, r = 1.10, λ = 0.01 as a benchmark. The initial mass at the origin is 3.67 H, then falls through zero and becomes unstable. The mass about a new minimum ultimately approaches 11.31 H. A second example, r = 1.001, starts light at 0.358 H but is already close to the transition.

For K = k/H with a(0) = 1, let u = √(2k³) S_k/H. We solve the second-order linear mode equation

    u″ + 3u′ + [K² exp(−2N) − μ²d(N)] u = 0.

The instantaneous Gaussian initial state uses w = √(K² + μ²(r²−1)), u(0) = K√(K/w), u′(0) = (−1−iw)u(0). This is a finite-time choice for the rescaled field aS, with Im(u u′*) = K³ at the start. No homogeneous sign is inserted. The infrared cutoff K ≥ 1 excludes longer waves. Such waves can affect spatial agreement. An alternative massless de Sitter initial state is included as a sensitivity check.

Use only the growing band 1 ≤ K < exp(N)μ√d when d > 0. The diagnostic variance in units H² is A = ∫ |u|² d ln K / (4π²) on that band. This is a finite band estimate, not the full renormalized field variance. The ratio Q = 3λA/(μ²d) estimates when the quartic interaction matters. The linearly extrapolated Q = 1 time is an indicator of loss of linearity, **not a settling time**.

| Initial r | Wells appear | Linear Q = 1 estimate | Relative to horizon exit |
|---:|---:|---:|---|
| 1.001 | 0.004 | 1.695 | Earlier |
| 1.10 | 0.381 | 2.056 | Earlier |
| 1.20 | 0.729 | 2.404 | Later |

Units are e-folds. The Q = 1 marker crosses horizon exit near r = 1.167 under these assumptions. For r = 1.10 the mass about either minimum at that marker is about 8.52 H. The [scan](onset.csv) also reports the correlation between opposite points using the spectrum weighted by sin(KR)/(KR), R = 2 exp(−2.29216). For Gaussian signs the pair agreement is 1 − arccos(ρ)/π. Pair agreement cannot establish agreement across the sphere.

## 3 · A three-dimensional test

At Q = 0.1, or N ≈ 1.775 for the benchmark, we transfer the amplified band to a classical grid. This is a numerical approximation, not a prescribed time when signs stop changing. Sample 512 logarithmically spaced plane waves with random isotropic directions and two independent standard normal quadratures per wave. Use the same complex random draw for u and u′ to retain field–velocity correlations. Normalize y = S√λ/M and use comoving coordinates in 1/H units. The classical evolution is

    y″ + 3y′ = exp(−2N) Δ_grid y + μ² (d − y²)y.

A 31³ grid with spacing 0.025 and free boundaries surrounds a central sphere of radius exp(−2.29216). We classify all 257 grid sites in this sphere. The exterior margin is 0.274, greater than the remaining continuum light travel distance exp(−1.775) ≈ 0.169. No hard discrete causality claim is needed. A damping, force and drift integrator evolves the field to N = 6 with step ≤ 0.015. The energy test below checks for future sign changes without assuming the field freezes then.

| Outcome at N = 6 | Count | Fraction of 160 |
|---|---:|---:|
| All sampled values negative, matter-favoring | 47 | 29.4% |
| All sampled values positive, antimatter-favoring | 44 | 27.5% |
| Both signs present | 69 | 43.1% |

Overall 91 of 160 grids were uniform. The conditional 95% binomial interval is about 48.8–64.7%. This measures finite sampling uncertainty alone. The exact sign symmetry gives equal expected counts for the two uniform outcomes. The difference of three in this sample is no evidence of a matter preference. In 61 of 160 runs the fraction of negative sites differed between horizon exit and N = 6 even though the broad three-way classification did not change.

## 4 · A sufficient condition for keeping a sign

The following proof applies to the continuous-time, fixed spatial lattice without additional forcing. It does not rely on an overdamped light-field equation.

Write h for the grid spacing, vᵢ = yᵢ′, and sum each undirected nearest-neighbor link once. Define

    Eᵢ = vᵢ²/2 + μ² (yᵢ⁴/4 − d yᵢ²/2)
    E = Σᵢ Eᵢ + exp(−2N) Σ_links (yᵢ − yⱼ)²/(2h²).

The force from each link cancels the field derivative of its link energy. The rest gives

    E′ = −3 Σᵢ vᵢ² − μ² d′ Σᵢ yᵢ²/2 − exp(−2N) Σ_links (yᵢ − yⱼ)²/h² ≤ 0.

Here d′ ≥ 0. A decreasing total alone cannot prevent a single site from changing sign. At a test time N₀ let B² = 1 + 2√(E(N₀)/μ² + n_sites/4). Since d ≤ 1, each shifted potential is bounded below by μ²(yᵢ²−1)²/4 after adding μ²/4. Therefore |yᵢ| ≤ B at every later time. Any site has at most six neighbors, giving a bound on its gradient force |Fᵢ| ≤ 12B exp(−2N)/h².

    Eᵢ′ ≤ −3vᵢ² + Fᵢvᵢ ≤ Fᵢ²/12
    Eᵢ(N) ≤ Eᵢ(N₀) + 3B² exp(−4N₀)/h⁴,    N ≥ N₀.

If the right side is strictly negative, yᵢ cannot reach zero, since its energy there would be vᵢ²/2 ≥ 0. This is a sufficient condition, not a necessary one. At N₀ = 6 the worst adjusted value over all sampled sites and benchmark runs was about −14.04. Thus the numerically obtained states meet the condition by a large margin, including sites on opposite sides of a boundary. The theorem applies to the specified classical continuation through the remaining inflationary stage. The numerical trajectories are not interval-certified.

## 5 · Checks and open problems

- Halving the time step for 40 matched seeds and halving both spacing and step for 24 matched seeds caused no three-way classification changes. The refinement uses 61³ sites. A small-grid independent differential-equation check found a factor of about four less error each time the step halved, as expected for second order.
- [Paired comparison](paired.txt) keeps random modes fixed across three choices Q = 0.03, 0.1 and 0.3. It yielded 32, 33 and 33 uniform outcomes in 64 trials. In [other sensitivity tests](checks.txt) the band and sampled modes can change together. The alternative initial state gave 37 of 64 uniform compared with 28 of 64 in the matched baseline subset. State choice matters.
- A separate [timing series](timing.txt) used 64 seeds per starting ratio. It produced 44, 40 and 30 uniform grids for the three r values above. These samples are too small to infer a precise law.
- The lattice excludes fluctuations that enter the growing band after the transfer, fresh quantum noise, tunneling, unresolved spatial structure, feedback on χ, thermal restoration, and the particle decays themselves. Late domain walls may be thinner than a cell. The inequality is not a continuum proof as h → 0. These limits prevent interpreting 91/160 as a physical cosmic probability or a direct improvement over Step 39.
- A decisive next test is to include additional shorter modes as the horizon evolves and measure how often they create a new opposite-sign region. Any later reheating must also preserve the choice, as discussed in Step 37.

## Reproduction

Use Python 3, NumPy, SciPy, Matplotlib and a C++17 compiler on Linux. The archive contains the source, not a precompiled library. Run in the extracted folder.

```sh
export OPENBLAS_NUM_THREADS=1
g++ -O3 -std=c++17 -shared -fPIC lattice.cpp -o lattice.so
python grid.py
python scan.py > scan.txt
python checks.py > checks.txt
python paired.py > paired.txt
python timing.py > timing.txt
python figure.py
```

[Baseline trials](trials.csv) include the number of sites, negative fraction, fraction satisfying the sufficient condition, largest adjusted site energy and total energy per site at each of three times. Output values may vary slightly across systems.

## Research context

- [Linde, Hybrid Inflation](https://arxiv.org/abs/astro-ph/9307002) gives the two-field mechanism behind the changing sign of the curvature.
- [Lyth, Issues concerning the waterfall of hybrid inflation](https://arxiv.org/abs/1005.2461) discusses limits on the linear and classical treatment of unstable modes.
- [Lyth, Primordial black hole formation and hybrid inflation](https://arxiv.org/abs/1107.1681) discusses fluctuation growth for a heavy field.
- [Earlier project notes](https://github.com/mayachee/cosmic-origins/blob/f4e0906c047e9cca8017a16f3e0e8fa30bfa6809/COSMIC-ORIGINS-33-36.md) define the assumed link between field sign and a later decay bias. The numerical choices, grid statistics and energy argument here belong to this exercise.
