# Cosmic Origins 38 · Can random fluctuations give a whole region one sign?

**A shared fluctuation can do it if the field settles early. If the field keeps wandering, the expanding region breaks into many competing choices.** A symmetric model gives exactly equal probabilities for the two uniform outcomes. It does not tell us why we observe a matter excess.

![Probabilities before reheating](one-choice.png)

## What is being counted?

A negative field in a region means its future decays favor matter, following the convention in Step 36. A positive field favors antimatter. “All matter” means every resolved region has the matter-favoring sign. There may still be antiparticles. Uniformity is a stricter criterion than a net excess or agreement with observations after later domain evolution.

The core question is whether the field stops changing sign before or after the scale of our observable universe grows beyond the inflationary Hubble radius. An e-fold multiplies lengths by e. The Step 37 example gives 46.5583 e-folds in all, of which 44.2662 are needed to expand a reference patch to the size of the present observable region. That leaves about 2.2922 e-folds for fluctuations shared by the entire region before its parts start to evolve independently.

## 1 · A model that chooses neither sign in advance

Take a light spectator field S during an approximately constant-H inflationary stage. Neglect its drift and start its coarse value at zero. This is a symmetric starting condition, not a derivation of the initial quantum state. Over a time interval of ΔN e-folds approximate the stochastic change by

    ΔS = [H/(2π)] √ΔN Z,     Z ~ Normal(0,1).

This is a leading light-field approximation. We treat horizon crossing as sharp and use H = H_I = 0.495 GeV for the entire stage. Curvature near the entrance of the closed model can change that approximation. In dimensionless units X = 2πS/H the shared field at exit has variance n₀ = 2.2922. The physical root mean square is about 0.119 GeV. No pre-existing homogeneous displacement or preferred sign was inserted. A different initial width or a substantial drift would change the numbers.

After exit each doubling of the length gives eight daughter regions. Each inherits its parent's field and receives independent noise of variance Δ = ln 2. This discretization is a choice. At the chosen stopping time we assume the sign becomes fixed and later fluctuations cannot create new domains. We do not derive when this happens. A single region agrees with itself automatically.

For every realization, reversing the initial shared fluctuation and every later kick gives a realization with identical probability and reversed signs. Thus

    P(all matter) = P(all antimatter) = ½ P(all agree).

This proof survives changes in the branching rule and even nonlinear evolution if both the initial law and the evolution respect sign reversal. Symmetry alone does not fix P(all agree).

## 2 · How quickly do disagreements appear?

Let Φ be the standard Gaussian cumulative distribution. Conditional on a shared field x, the chance all eight daughters are positive after one split is Φ(x/√Δ)⁸. Averaging over x gives 0.229218 for one sign. The equally likely negative outcome doubles the uniform probability. With completely independent fair signs the answer would be just 2/256 = 0.78125%. The shared past makes a large difference.

At greater depth, use Q₀(x) = 1 for x > 0 and 0 for x < 0. For branching factor b, Δ = ln(b)/3, and

    Qⱼ₊₁(x) = [ E_Z Qⱼ(x + √Δ Z) ]ᵇ
    P(uniform either way) = 2 E_X Qⱼ(X).

The power is taken inside the average over ancestors. Treating all final cells as independent would discard their common history.

| Length doublings after exit | Cells | All matter | Either uniform sign | Either sign with binary splits |
|---:|---:|---:|---:|---:|
| 0 | 1 | 50.00% | 100% | 100% |
| 1 | 8 | 22.92% | 45.84% | 53.03% |
| 2 | 64 | 5.61% | 11.21% | 15.46% |
| 3 | 512 | 0.638% | 1.277% | 2.222% |
| 4 | 4,096 | 0.0306% | 0.0612% | 0.1427% |

Binary splitting uses three stages for each length doubling, keeping the total duration and cell count the same. The difference in the last column measures sensitivity to this choice. At one doubling, the octree model needs about 2.82 shared e-folds to reach a 50% chance of either uniform outcome. This is a conditional statement about the tree, not an observational constraint on inflation.

## 3 · A bound if the field stays light until the end

Now change the stopping assumption. Let the field diffuse freely for all 44.2662 e-folds after exit. Follow one prescribed lineage from each of the 512 third-generation regions until the end. Global agreement requires agreement on this subset. In this model the 64 second-generation ancestors have marginal Gaussian variance v = n₀ + 2 ln 2 = 3.67845. Conditional on their values, the remaining 512 path increments are independent with variance w = 44.2662 − 2 ln 2 = 42.87987, including the third split.

For any positive threshold a, divide the all-positive event into two cases. At least one ancestor is above a, or all ancestors are at most a. A union bound controls the first. For the second, each terminal path has conditional probability at most Φ(a/√w) to finish positive. Including the negative mirror event,

    P(global agreement) ≤ 2 [64 Φ(−a/√v) + Φ(a/√w)⁵¹²].

Setting a = 12 gives 8.003 × 10⁻⁸ as a rounded-up upper bound. The inequality needs no assumption of independence between the 64 ancestors. Direct numerical integration of the 512 selected paths gives about 9.98 × 10⁻²² for agreement on that subset, also an upper estimate for global uniformity. The simple bound alone proves less than one in ten million within this late diffusion model. The simulation of early settling cannot directly measure this very rare event.

The two calculations involving 512 cells ask different questions. The table fixes signs after three doublings. The bound keeps fluctuating for about 42 more e-folds after the third split. Neither calculation includes subsequent smoothing, annihilation or domain-wall motion.

## 4 · What if reheating weakens the original choice?

This separate sensitivity test assumes each region has reached a cold minimum before reheating. Step 37's example gave remaining magnitudes m of 0.8552, 0.3498 and 0.0001642 for relaxation ratios 1, 10 and 100. Add one independent Gaussian perturbation of width σ = 0.05 in units of the cold field magnitude after heating, to each final cell. This illustrative noise is an assumption. The sign reversal probability is f = Φ(−m/σ). Replace Q₀ by 1−f on the positive side and f on the negative side.

For eight regions, ratios 1 and 10 retain about 45.84% uniformity. At ratio 100 it drops to 0.7813%, close to independent signs. Vary f in probabilities.csv. The correspondence between the inflationary cells and thermal noise volumes is unknown. This exercise cannot predict a physical survival rate.

## Reproduce

Use Python 3, NumPy, SciPy and Matplotlib. Run in this folder.

```sh
python choice.py
python verify.py
python late.py
python figure.py
```

The calculations are standalone. The [input values](choice.py) reproduce selected values from Step 37. The [simulation checks](checks.txt) use 120,000 seeded realizations at each of three depths. They also test the bivariate Gaussian identity, the limit of fully random signs, grid refinement and direct Gaussian integration. See [probabilities.csv](probabilities.csv) for both splitting schedules and [late-results.txt](late-results.txt) for the bound. No measurements of a cosmic sign probability are used.

## What is still missing?

The Step 36 potential need not be nearly flat during inflation. The ratios of its curvature and barrier height to H, as well as the initial state and thermal couplings, determine when the drift and noise change. The next test is to evolve that double-well field with drift and noise and check how often regions switch wells without imposing a stopping time. Even a mechanism producing nearly perfect agreement still needs an independent explanation for the observed abundance.

## Research context

- [Hardwick and collaborators, The stochastic spectator](https://arxiv.org/abs/1701.06473), Eq. 1.1, motivates the light-field noise law.
- [Harvesting primordial black holes from stochastic trees with FOREST](https://arxiv.org/abs/2501.05371) explains why nearby patches share an early stochastic trajectory and evolve separately later.
- [Cosmic Origins Steps 33–36](https://github.com/mayachee/cosmic-origins/blob/f4e0906c047e9cca8017a16f3e0e8fa30bfa6809/COSMIC-ORIGINS-33-36.md) gives the earlier sign convention. The numerical tree, stopping rule, thermal kick and bounds in this note are our illustrative exercise.
