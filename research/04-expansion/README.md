# Cosmic Origins · Can expansion select exactly three large directions?

**Result for this model.** All nine compact directions can react simultaneously. The equations determine a finite amount of opportunity for winding removal without a prescribed attempt count. Three is the most frequent outcome for one of our settings. At every constant interaction strength the probability of exactly three eventual releases is below 31.9% under the assumptions below. This bound is specific to the model.

Open **expansion-lab.html** to explore the distributions and watch one example develop. The top panel compares runs. The bottom panel is one selected history, which always uses the same setting.

![Distribution of winding releases](expansion-test.png)

## What changed

The previous 93.7% result referred to passing three consecutive stages in an artificial stopping rule with 300 chances per stage. Here all nine directions are present from the outset. There is no ordering of directions and no fixed attempt budget. We also changed the encounter law. The new calculation replaces the straight-segment contact formula with a phenomenological string gas rate. It does not isolate which single change caused the difference.

### Research basis and additional assumptions

The background equations follow [Easther, Greene, Jackson and Kabat, Eqs. 5–7 and 27](https://arxiv.org/pdf/hep-th/0409121). The pressure and energy conventions are also described by [Greene, Kabat and Marnerides, Sec. 3](https://arxiv.org/pdf/0908.0955). The discrete irreversible reaction model, initial conditions, redistribution rule and bounds below are our exercise. The numbers are not results from those papers.

Use a homogeneous nine-dimensional spatial torus in string frame with α′ = 1, Rᵢ = exp(xᵢ), Hᵢ = dxᵢ/dt, and shifted dilaton φ = 2Φ − Σxᵢ. In string units the initial radii are one and the initial Hᵢ vanish. Choose the negative branch of the dilaton velocity. Write E for total energy and Pᵢ for directional pressure times volume.

    4π² exp(−φ) [(dφ/dt)² − Σ Hᵢ²] = E
    d²φ/dt² = [(dφ/dt)² + Σ Hᵢ²]/2
    dHᵢ/dt = (dφ/dt) Hᵢ + exp(φ) Pᵢ/(8π²).

Each direction starts with one winding pair of opposite signs and a balancing momentum pair. Before release Eᵢ = 2Rᵢ + 2/Rᵢ and Pᵢ = −2Rᵢ + 2/Rᵢ. Thus every pending direction remains exactly at Rᵢ = 1, Eᵢ = 4 and Pᵢ = 0. This exact balance is a strong initial condition.

Assign each pending pair the removal hazard γ exp(φ + 2xᵢ)/π per unit string-frame time. This uses the slow-string coefficient of Eq. 27 with a free multiplier γ, zero equilibrium winding occupation and one pair per pending direction. We replace continuous abundances by discrete jumps with independent exponential thresholds. We omit inverse production and momentum annihilation. The rate contains the volume through exp(φ) = exp(2Φ)/∏Rᵢ. It does not include a separate cutoff at three dimensions.

When the pair disappears, put a fraction η of the released energy into momentum along that direction and the remainder into pressureless matter, with 0 ≤ η ≤ 1. Set

    Eᵢ = 2(1+η)/Rᵢ + 2(1−η),     Pᵢ = 2(1+η)/Rᵢ.

Allow a constant extra pressureless comoving energy C ≥ 0, so E = C + ΣEᵢ. Energy is continuous at each jump. Between jumps dE/dt = −Σ Hᵢ Pᵢ. The baseline uses C = 0, η = 1. At Rᵢ = 1 inverse reactions and string-scale corrections could matter substantially. This is not a thermal equilibrium treatment.

## Reduction and growth

For a numerically convenient clock write u = φ₀ − φ, s = −dφ/dt > 0, pᵢ = Hᵢ/s, D = 1 − Σpᵢ² and B = E/D = 4π² s² exp(−φ). A prime denotes d/du. The gravitational equations give

    xᵢ′ = pᵢ,     pᵢ′ = (D/2)(Pᵢ/E − pᵢ),     B′ = −B Σpᵢ².
    dΛᵢ/du = 2a exp(−u/2)/√B  for each pending pair,  a = γ exp(φ₀/2).

Λᵢ is the integrated hazard. At release B remains continuous. For n pending directions,

    4n + C ≤ E ≤ B ≤ B₀ = 36 + C.

This bound follows from energy positivity, the gravitational constraint and monotonic B. The initial string coupling is exp(φ₀/2) since all radii equal one. The multiplier γ and initial coupling enter the dimensionless equations as a product. We have no independent calibration of this product. Large effective values are sensitivity tests, not an assumption that a large string coupling is perturbative.

A released direction grows without bound in the mathematical long-time limit of the stated equations. Indeed pᵢ stays nonnegative. If its radius stayed bounded, its positive pressure would have a fixed lower bound Pmin. Then pᵢ′ = Pᵢ/(2B) − Dpᵢ/2 ≥ Pmin/(2B₀) − pᵢ/2, forcing persistent positive growth, a contradiction. The clock covers arbitrarily late times since ds/dt lies between −s² and −s²/2. Pending directions stay at one. Hence the eventual unbounded-radius count equals the final removal count in this model. A finite-time release need not imply a visibly large radius yet. These are string-frame statements with no late-time dilaton stabilization or observational cosmology.

## Uniform upper bound on exactly three releases

For a > 0 set b = 6a/√B₀ and z = b [1 − exp(−u/2)]. This compresses the infinite future into 0 ≤ z < b. The case a = 0 has no events. If k pairs have disappeared, n = 9−k remain. In z the total event hazard is

    rₖ = (2n/3) √(B₀/B).

Using the previous bounds and n ≤ 9 gives

    2(9−k)/3 ≤ rₖ ≤ 2√(9−k) ≤ (18−k)/3.

The last inequality follows by squaring, with difference k²/9. Neither B nor rₖ needs to be constant. Couple each successive holding time to the same independent unit exponential threshold in three processes. Integrating the lower and upper constant rates against time bounds each real holding time. Therefore the number of removals by z = b lies stochastically between two pure counting processes. The slow process counts nine independent clocks of rate 2/3. The fast process counts 18 clocks of rate 1/3. For comparisons up to four events only the first four holding times matter.

Let p = 1 − exp(−b/3), F distributed as Binomial(18,p) and S as Binomial(9,1−(1−p)²). For K actual releases,

    P(K = 3) = P(K ≥ 3) − P(K ≥ 4) ≤ P(F ≥ 3) − P(S ≥ 4).

Compute the right side by grouping 18 independent Bernoulli trials into nine disjoint pairs. F counts successes and S counts pairs touched by at least one success. This grouping is a convenient calculation of the two marginals. The difference equals P(F ≥ 3 and S ≤ 3) in that grouping.

Conditioning on F = i gives a polynomial in the degree-18 Bernstein basis. Its nonzero coefficients for i = 3,4,5,6 are 1, 29/85, 1/17 and 1/221. To count i successes touching k pairs, choose k pairs, then i−k of those to be doubles, then one of two positions for each singleton. Divide the sum over k ≤ 3 by the number of ways to choose i positions from 18.

Bernstein basis functions are nonnegative and sum to one. Consequently the polynomial cannot exceed its largest coefficient on any subinterval after subdivision. Four exact midpoint subdivisions give 16 subintervals. The largest resulting coefficient is

    99880968309689719581 / 313594649253062377472 = 0.318503420092… < 0.319.

This is an upper bound, not an attained optimum. The script bound.py uses rational arithmetic, including the final comparison. certificate.csv contains the subinterval bounds. The argument works for all nonnegative a, C and all η in [0,1]. It also holds at an earlier stopping time fixed by a given u, by replacing b with z(u). It does not cover nonzero initial radial velocities, unequal starting radii, repeated pair creation or other rate laws.

Before any release B = B₀. The exact probability of never releasing a pair is exp(−6b). The probability of any additional event after time u is at most 6b exp(−u/2), since the total z rate never exceeds six.

## Numerical results

The ten baseline settings each use the same 12,000 independently drawn nine-component exponential threshold vectors for paired comparisons. The main run ends at u = 14 with step 0.05. Each history evolves all nine radii simultaneously. The table gives finite-time estimates and the most common number of releases.

| Strength a | Most common count | Exactly three |
|---:|---:|---:|
| 0.20 | 1 | 7.58% |
| 0.45 | 2 | 24.19% |
| 0.60 | 3 | 27.49% |
| 0.80 | 4 | 23.95% |
| 1.50 | 6 | 4.98% |

At a = 0.60 the count is 3,299 of 12,000, with a sampling standard error of about 0.41 percentage points. The infinite-future tail bound there is 0.33 percentage points at u = 14. Halving the step gave 27.51%. Extending to u = 20 gave 27.47%. With C = 36 and 108 the most common counts changed to two and one, respectively, at fixed a = 0.60. Those are changes to initial energy. The exact certificate covers them too.

Three releases and three large radii are different finite-time questions. At u = 14, 26.31% of baseline histories at a = 0.60 have exactly three radii more than doubled. None has exactly three exceeding five times their initial radius. In the η = 0 control the three-release share was 27.72%, yet no run had exactly three doubled radii at that endpoint. The pressureless energy delays growth. The chosen illustrative path reaches radii around 16.6 at u = 100 for its three released directions, and keeps the other six at one.

## Checks and files

Run `python bound.py`, `python expansion.py`, `python check.py`, `python plot.py` and `python build.py` using Python 3 with NumPy, SciPy and Matplotlib. Run `node check.js` for the interactive logic. The output logs are bound-results.txt, refined.txt and checks.txt. The fixed-step solver rounds jumps to the nearest step boundary. The adaptive solver locates each event and integrates B separately. Across 96 baseline histories at a = 0.60 both gave identical removal counts. Their largest absolute difference in final radius was 0.00422. The adaptive constraint error stayed below 1.1 × 10⁻⁹.

The principal next physical test is whether a geometry-sensitive encounter rate derived for anisotropic, dilute wound strings can suppress a fourth release while allowing the first three. [Successive fluctuation models](https://arxiv.org/abs/1212.2115) explore related mechanisms under different assumptions. No claim about the true probability of a three-dimensional universe follows from our toy bound.
