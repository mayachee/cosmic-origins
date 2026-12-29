# Cosmic Origins 46 · Can measured quark physics choose the matter sign?

**The quark measurements alone leave both signs possible.** A simple coupling to curvature gives a negligible preference. A hypothetical pair of heavy fields amplifies it, but an independent real coupling still chooses the sign. The measurements do not establish that either interaction exists.

![The two-field example with fixed quark inputs and varying q](quark-test.png)

## What the previous step actually required

Step 45 introduced a potential term −ξ F² R sin θ. The angle θ changes sign under the combined particle–antiparticle and spatial reflection operation CP. Its positive branch favors matter in the fixed decay convention. The parameters are F = 4.7832 × 10¹⁶ GeV and R = 12H² = 2.94218 GeV² during the constant-H inflationary example.

For a force starting at the instability with no homogeneous initial displacement, the shift of the growing mode in units of its RMS is ξ/(4.50892 × 10⁻¹⁸). Adding that number to each Step 45 seed gives the new sign. A shift of 1.920 standard deviations makes roughly 95% of the early sample positive at every grid point. This corresponds to ξ₉₅ ≈ 8.66 × 10⁻¹⁸. The 95% goal is an illustrative threshold in this simulation. It is not an observational constraint. Step 43 separately fitted the amount of matter excess on a uniform branch.

## 1 · A measure of CP violation that survives quark basis changes

The Particle Data Group [CKM review](https://pdg.lbl.gov/2025/reviews/rpp2024-rev-ckm-matrix.pdf#page=13) reports a quark mixing invariant J of about 3.12 × 10⁻⁵. It measures CP violation in quark mixing. Identifying it directly with ξ has no justification in this project.

Consider a simple analytic interaction that uses the Standard Model quark Yukawa matrices as its only sources of quark flavor structure. Set A = YᵤYᵤ† and B = Y_dY_d†. Use the dimensionless CP-odd combination

    I = Im det(AB−BA)/2 = Im Tr[(AB−BA)³]/6
      = J (y_t²−y_c²)(y_t²−y_u²)(y_c²−y_u²)
          (y_b²−y_s²)(y_b²−y_d²)(y_s²−y_d²).

The sign convention takes J = Im(V_ud V_cs V_us* V_cd*) and orders the quarks as (u,c,t) and (d,s,b). See the [weak-basis invariant derivation, Eqs. 1–2](https://arxiv.org/pdf/hep-ph/9411288#page=2). A simultaneous basis change conjugates the commutator and preserves its determinant. Complex conjugation reverses I. Making two quarks of equal charge degenerate kills this measure.

For same-scale inputs, use central Standard Model running couplings in the modified minimal subtraction scheme from [Table 2 of arXiv:2510.01312](https://arxiv.org/pdf/2510.01312#page=14), based on PDG 2024 inputs. Reconstruct J from the three angles and phase. The rounded central inputs give J values within 1% of the separately tabulated J. The higher-scale values are extrapolations in the Standard Model. No running from the extra model fields or uncertainty propagation is included.

| Input scale in GeV | Reconstructed J | I |
|---:|---:|---:|
| 10³ | 3.21 × 10⁻⁵ | 4.72 × 10⁻²⁵ |
| 10⁷ | 3.53 × 10⁻⁵ | 9.62 × 10⁻²⁷ |
| 10⁹ | 3.66 × 10⁻⁵ | 2.49 × 10⁻²⁷ |
| 10¹² | 3.80 × 10⁻⁵ | 4.64 × 10⁻²⁸ |
| 10¹⁶ | 3.95 × 10⁻⁵ | 7.32 × 10⁻²⁹ |

Choose 10¹² GeV as an illustrative matching scale because it is the earlier parent mass. Matching means specifying how the heavy fields enter a lower-energy description. The scale scan compares different input assumptions. A physical prediction would also evolve and match the operator coefficients. The small polynomial I is not a universal bound on all CP effects. For example, [nonpolynomial dependence can change the suppression](https://arxiv.org/abs/0811.0442).

## 2 · Test a direct curvature interaction

Assume ξ = C_R I with real C_R. At the chosen matching scale C_R = 1 gives ξ = 4.64 × 10⁻²⁸. This shifts a seed by 1.03 × 10⁻¹⁰ standard deviations. None of the stored early grid classifications changes. Reaching the illustrative threshold requires C_R ≈ 1.86 × 10¹⁰ in this normalization. The quark data do not determine C_R.

A numerical coincidence is easy to misread. For a standard normal seed shifted by b, the signed average of its sign is erf(b/√2). Here that number is 8.22 × 10⁻¹¹, close to the observed baryon yield. It is a difference in sign probabilities. To get a mean charge per entropy, multiply by the local fitted yield 8.70 × 10⁻¹¹. The result is about 7.15 × 10⁻²¹ in the idealized equal-weight average. A single uniform region is a different observable.

## 3 · Can a high mass scale amplify the preference?

Consider a separate potential term −C_V I M⁴ sin θ. With M = 10¹² GeV the same force during inflation would correspond to

    ξ_equivalent = C_V I M⁴/(F² R) = 6.90 × 10⁻¹⁴ C_V.

A coefficient of 1.25 × 10⁻⁴ would reach the old 95% threshold if nothing else changed. This term persists when R changes. It is not a derivation of the gravitational operator. We assume the same zero initial mean and abrupt activation as Step 45. A pre-existing force could change the initial state. The M⁴ dependence is a hypothesis about a heavy threshold, not a consequence of the measured CKM phase.

### One heavy field changes the original potential

Let a real CP-odd heavy scalar B have potential

    V_B = M² B²/2 − M³ B (p sin θ + q I).

Here p and q are real, and the term proportional to I assumes a transfer of quark CP violation that has not been derived microscopically. Minimizing with respect to B gives −M⁴(p sin θ + q I)²/2. The cross term has C_V = pq, but the accompanying sin²θ term adds a negative curvature of magnitude p²M⁴/F² at the origin.

Taking q = 1 and using the naive 95% value for p changes the original magnitude of the unstable curvature by a factor of 1.55 million. This invalidates the unchanged-field estimate. Restricting the new curvature to at most the existing one gives |p| ≤ 1.01 × 10⁻⁷. Recomputing the growing spectrum and growth rate on 151 values of p in that interval gives a maximum positive probability of about 50.03% at a single point for q = 1. This is a sensitivity test under a stated restriction, not a general limit on all possible mediators.

### Two heavy fields cancel the unwanted term at tree level

Now take equal masses M for a CP-odd scalar Bₛ and CP-even scalar B_c. Use

    V_pair = M² (Bₛ²+B_c²)/2
             − M³ [Bₛ(p sin θ + q I) + B_c p cos θ].

Minimization gives

    ΔV = −M⁴ [p² + q² I² + 2pq I sin θ]/2.

Because sin²θ + cos²θ = 1 the p² term exerts no angular force. This relies on equal masses and matched couplings. We subtract the angle-independent vacuum energy, as in the earlier fixed-background model. Its p² term alone is about 5 × 10⁴³ GeV⁴ for p = 0.01, much larger than the reference background. No mechanism fixing that vacuum energy is supplied. The correction to the canonical kinetic coefficient is (p M/F)² ≈ 4.37 × 10⁻¹⁴ in the adiabatic limit.

Using p = 0.01 and |q| = 0.01 as trial values yields |ξ_equivalent| ≈ 6.90 × 10⁻¹⁸, or 1.530 standard deviations. These are chosen numbers. Reclassifying the original 8,192 regions using their stored minima and maxima gives

| q | All matter-favoring | All antimatter-favoring | Mixed |
|---:|---:|---:|---:|
| −0.01 | 256 | 7,309 | 627 |
| 0 | 3,083 | 3,072 | 2,037 |
| +0.01 | 7,281 | 251 | 660 |

A single point favors matter with probability 93.70% in the positive case. The entire grid does so in 88.88% of cases. Delaying the transition by one or two e-folds reduces the all-positive count to 3,233 or 1,235 out of 4,096, respectively. The figure uses the same early samples for every q. Its curves represent initial growing signs. A separate homogeneous evolution of 18 test seeds verifies the sign choices. A new spatial evolution with the heavy fields, the thermal history of the new potential, and late domain walls have not been simulated.

## 4 · Why this still leaves the sign open

With fixed decay convention and fixed quark measurements, both +q and −q give the same CP-conserving angular potential at this order. They reverse the CP-odd force. Redefining the heavy field reverses both p and q and leaves pq unchanged. Changing only q changes a physical relative sign in this test. This provides two models with identical quark inputs and opposite preferences. A mechanism specifying the relative sign is still needed.

There is also a stability problem. Raising the cosine field's squared mass to M²(1+δ) introduces a residual curvature with magnitude |δ/(1+δ)| p²M⁴/F². A fractional splitting of order 1.02 × 10⁻¹⁰ already competes with the old unstable curvature for p = 0.01. A rotation symmetry of the pair can enforce equality in isolation. The original angular potential and the new CP source break that symmetry. Whether quantum corrections preserve the needed accuracy after these breakings is a concrete next test.

## Reproduction

Use Python 3 with NumPy 2 or newer, SciPy, mpmath and Matplotlib. Run in the extracted directory.

```sh
export OPENBLAS_NUM_THREADS=1
python match.py > results.txt
python verify.py > checks.txt
python pair.py > pair.txt
python figure.py
```

The three extrema CSVs are fixed inputs from Step 45. Each records the minimum, maximum and center of a normalized field over the earlier grid. The scripts include the earlier background and power spectrum functions. The determinant and trace verification uses 60 decimal digits and checks unitary rotations, conjugation and degeneracies. The heavy-pair check differentiates the eliminated potential with 80-digit arithmetic. The numerical checks establish consistency within these assumptions. They cannot confirm a new particle or cosmological mechanism.
