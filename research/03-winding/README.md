# Cosmic Origins · Why might only three dimensions grow large?

**Result.** Matching the positions of two moving strings singles out three as a generic upper limit for exact local contact in a thin, straight-segment model. Geometry also permits contact in one and two dimensions. A finite interaction range removes the strict cutoff. Choosing exactly three large dimensions requires additional dynamical assumptions.

Open **winding-lab.html** locally to vary the segment orientations, interaction range, initial separations and number of attempts. Try the three buttons first.

![Illustrative stopping rule](winding-test.png)

## Connection to cosmology

The Brandenberger–Vafa idea starts with compact spatial directions. Strings wrapping a direction can resist its expansion because stretching a winding costs energy. Strings with opposite winding can sometimes meet and remove winding, potentially releasing that constraint. A string traces a two-dimensional surface through spacetime. The generic intersection dimension of two such surfaces in d + 1 spacetime dimensions is 2 + 2 − (d + 1) = 3 − d when they meet transversely. A negative count signals that a generic intersection is absent. A nonnegative count does not guarantee contact within finite lengths or times.

Published models reach different conclusions depending on conditions.

- [Easther et al., String windings in the early universe](https://arxiv.org/abs/hep-th/0409121) find that initial conditions strongly affect how many directions become large. Their model has no generic sharp selection of three.
- [Greene, Kabat and Marnerides, Dynamical Decompactification and Three Large Dimensions](https://arxiv.org/abs/0908.0955) find a distinction between three and more than three directions for dilute winding strings after a transition to a radiation regime. Their initial hot regime can remain trapped.
- [On three dimensions as the preferred dimensionality of space](https://arxiv.org/abs/1212.2115) studies how successive fluctuations could favor three, given assumptions about their timing, initial expansion and coupling.

Our exercise below isolates local geometry. The finite segments are not closed winding strings, and a contact is not necessarily a quantum interaction. The sequential rule is a separate thought experiment. No rate in this file is a measured cosmological rate.

## 1. One encounter

Set the segment length and relative travel distance during one time window to one. The separation between points on two segments can be written as

    b + s u − t v + τ w,   with s, t, τ in [−1/2, 1/2].

The first two parameters locate points on the segments. The third is their shared time. The three unit vectors give two tangents and a direction of relative motion. Sample them independently and isotropically. In the parallel control take v = ±u. Sample the midpoint offset b independently and uniformly inside the d-dimensional ball of radius R = 2 or 3. Contact means the minimum Euclidean distance is at most a, the chosen interaction range in units of segment length.

The matrix with columns u, −v and w has generic rank min(d,3). For d > 3, the set of offsets allowing exact contact has zero volume. When the segments are parallel the rank is at most two. For a positive, small range, contact scales as a raised to the number of unmatched coordinates, d − 3 for generic orientations in d > 3. This is a classical geometric estimate. It leaves out string fluctuations and quantum scattering.

## 2. Exact orientation average for this sampling rule

The allowed offsets form a sum of three centered segments, thickened by a ball of radius a. The whole body lies inside the sampling ball because R ≥ 1.5 + a. Let V(n) = π^(n/2)/Γ(1+n/2) be the volume of a unit n-ball, including V(0) = 1.

    P_d = Σ from j=0 to min(3,d) of
          c_j V(d−j) a^(d−j) M(d,j) / [V(d) R^d].

For independent directions c = (1,3,3,1). For parallel segments the first two segments combine into one segment of length two, giving c = (1,3,2,0). M(d,j) is the mean j-dimensional volume spanned by j independent random unit vectors, with M(d,0) = M(d,1) = 1.

    M(d,j) = product for k=1,...,j−1 of
             Γ((d−k+1)/2) Γ(d/2) / [Γ((d−k)/2) Γ((d+1)/2)].

To see the volume formula, adding a segment of length L to a convex body extends every fiber along the segment by L. The added volume is L times the projected volume perpendicular to the segment. Repeat on the projected balls and segments. Each subset of j vectors contributes its parallelotope volume times a (d−j)-ball volume. For the orientation average, the squared length of a unit vector perpendicular to the preceding k directions has a Beta((d−k)/2,k/2) distribution. This follows by normalizing a vector of independent standard Gaussians and taking the ratio of the two sums of squares. Its mean square root gives each factor above. At a = 0 the terms with exponent zero use a⁰ = 1.

At R = 2, exact zero-range contact in 3D has probability 3/256 for independent directions. With a = 0.01 the probabilities are about 1.3153% in 3D and 0.01536% in 4D. Their ratio is about 85.6 in this particular ensemble. The probability changes with R and the shape of the sampling region.

## 3. Independent numerical check

For each sampled position and orientation, collisions.py minimizes the separation over the parameter box. It checks every face by fixing each variable to either endpoint or treating it as free, then solves least squares on the free coordinates and rejects solutions outside the box. The parallel case combines the collinear directions. It uses a distance tolerance of 10⁻¹⁰. A total of 360,000 independent configurations were sampled across three ensembles. The same offsets were reused across the four range choices within each ensemble.

| Range 1% of length, 120,000 trials each | Expected contacts | Simulated contacts |
|---|---:|---:|
| Random orientations, 3D | 1,578.39 | 1,550 |
| Random orientations, 4D | 18.44 | 22 |
| Parallel orientations, 3D | 115.89 | 112 |

The counts check the analytic geometry. They cannot validate string cosmology.

## 4. An explicit assumption that can favor three

As a sensitivity test, attempt a sequence of stages d = 1 through 9. Advance once if at least one of m independent encounters at that stage makes contact. Stop on failure. Nine is just the test ceiling. Choose q_d = 1 − (1 − P_d)^m. The probability of stopping after exactly three successes is

    q₁ q₂ q₃ (1 − q₄).

For a = 0.01, R = 2 and random orientations, 10 attempts favor two stages, 300 favor three, and 30,000 favor four. At 300 attempts the chance of stopping after three is 93.7%. Changing to parallel orientations at that same setting reduces it to 25.1%. The plotted curves interpolate in m, while the interactive simulation uses whole attempts. For a > 0 and arbitrarily many attempts all nine stages eventually pass under this artificial rule. With strict zero range and generic orientations three becomes the limit.

This test presumes sequential release, independence, a reset of encounter statistics at each stage and a one-contact threshold. A real calculation must derive encounter rates and the fate of winding, including expansion, density, orientation correlations, reconnection probabilities, forces on compact directions and the time available before interactions cease. It must also explain why dimensions released from winding continue to expand and the others stay small.

## Reproduce

Run `python collisions.py` with NumPy, then `python chart.py` with Matplotlib and `python build.py` in this folder. Run `node check.js` to compare the page calculations against all 168 CSV scenarios and the three presets. The Python simulation uses fixed random seeds in checks.csv. The archive contains the generated HTML, graph, contact probabilities, numerical checks and full stopping distributions. P_0 means failure at the first stage and P_9 means all tested stages passed.
