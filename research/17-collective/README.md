# Cosmic Origins 17 · Can many quantum fields start expansion without an observer?

**Many fields can suppress fluctuations within a group of correlated records. This model gives no reason for the expanding group to be preferred.** We prepared a symmetric quantum state with two equally weighted groups. At the leading geometry, a calculation using the average stress of the positive-majority group gave three expanding dimensions and six finite ones. The full state's mean led to rapid contraction. The equations of gravity in this test receive a chosen mean. They do not explain how a closed quantum system acquires separate classical geometries.

![Quantum spread as the number of field modes increases](field-fluctuations.png)

Open **collective-lab.html** offline. Choose “Independent”, “All interacting records” and “Positive majority”. The first graph compares the mean and spread of an integrated field observable. The second panel explores all 118 geometries at the main coupling. The numbers in the figure and controls come from the attached calculations.

## 1 · What is interacting?

We model N identical scalar modes, one per field species. Each has an internal two-state record, labeled + or −, which specifies its local quantum state. A collective interaction favors agreement between records. After preparation the modes contribute to the same background geometry. They have no explicit direct coupling during expansion. The number of species, the record dynamics and their correlation with the modes are assumptions. The model is an effective theory of coupled records, with no derivation from an early-universe particle theory.

The local states are imported from Step 16. Let a be the field oscillator and b a partner. In the sector Nₐ + 2N_b = 2M, diagonalize

    H_pair = Nₐ − g (b†a² + b a†²)/(2√M),   M = 32,   g = 1/3.

Use its lowest eigenvector. Tracing the partner over each half of its momentum axis and normalizing defines two field density matrices ρ₊ and ρ₋ related by complex conjugation. They have zero first moments. For Q = a+a†, P = i(a†−a) and [Q,P] = 2i their covariance matrices are

    Γ± = [[1.06038475, ±0.22295160], [±0.22295160, 1.06038475]].

We use the density matrices themselves for the noise calculation. A Gaussian with the same covariance need not reproduce their fourth moments. The records in this step are effective sign labels. An actual momentum measurement is unnecessary to define the joint state mathematically.

## 2 · A concrete symmetric preparation

On the N record qubits take the all-to-all transverse-field Ising Hamiltonian

    H_rec = −J (Σᵢ Zᵢ)²/(2N) − h Σᵢ Xᵢ.

Z reads a sign and X flips it. J ≥ 0 encourages agreement and h > 0 mixes the signs. We use odd N to remove ties. The ground state has real strictly positive coefficients by connectedness and nonpositive off-diagonal entries. It is unique, permutation symmetric and even under flipping every sign. Consequently the positive and negative majorities have exactly equal norm squared for any finite N in this calculation.

One explicit joint construction maps each local sign |s⟩ to |s⟩|χₛ⟩, where χₛ purifies ρₛ and the two purifications are complex conjugates. For example, use the vectorized positive square root of ρₛ. Orthogonal labels make the map isometric. Apply its N-fold product to the ground state. The result is stationary under H_rec transported to the encoded subspace. Complex conjugation combined with sign exchange leaves it invariant. A field observable alone sees a mixture over sign strings, with product field states for any fixed string. This is a chosen encoding. We have not shown that a local cosmological interaction forms these records or that gravity couples to one majority separately.

For k minus signs, the normalized permutation-symmetric basis gives

    diagonal(k) = −J (N−2k)²/(2N),
    off-diagonal(k,k+1) = −h √[(N−k)(k+1)].

We fold k and N−k into the even sector. For odd N the central link adds its negative matrix element to the last diagonal entry. This enforces exact symmetry even when the splitting between even and odd energies is below numerical resolution. It avoids an artificial preference from numerical rounding. At N = 65,535 the even matrix is tridiagonal with 32,768 rows. The calculation does not store 2ᴺ amplitudes.

## 3 · An exact variance identity

Let Sᵢ be the normalized weighted stress for mode i, and S̄ = ΣSᵢ/N. Holding total source strength fixed as N varies makes the comparison about fluctuations rather than changing the strength of gravity. Write m = ΣZᵢ/N for the net agreement. Let μ± and v± denote local conditional means and variances. Define A = (μ₊+μ₋)/2 and B = (μ₋−μ₊)/2.

For any group of records in the construction above, put b = E[m] and w = Var(m) within that group. The law of total variance gives

    E[S̄] = A − B b,
    Var(S̄) = [(1+b)v₊ + (1−b)v₋]/(2N) + B²w.

The first term is the average quantum variance at a fixed sign string. The second is the spread of the means of different strings. It can survive even when N becomes very large. For the full symmetric state b = 0. If b₊ is the positive-majority mean, then w ≥ b₊² in the full state. Thus the full-state standard deviation is at least |B| b₊.

For independent signs J = 0, w = 1/N. The spread shrinks, yet the mean stays at A > 0. In this case the probability that a string's conditional mean is negative is at most exp[−N(A/B)²/2] by the bounded-variable tail inequality when 0 < A/B < 1. This is a statement about signs in a prepared oscillator state, not the chance of a universe.

## 4 · What the signs mean for the scalar field

In the reference geometry let T = κt and u = (f,q)ᵀ be real solutions of

    u″ + tanh(T) u′ + (m_field/κ)² u = 0.

The initial values are u(0) = (1/√(2D),0) and u′(0) = (0,√(D/2)). D is the regular Euclidean cap slope calculated in field.py. Define I, J_q and C by integrating f′², q′² and f′q′ respectively with weight sech(T) from zero to infinity (numerically T = 36). The observable in model units is

    S = I (Q²−1) + J_q (P²−1) + C (QP+PQ).

For the largest-volume geometry at λ = 0.775, with fluxes (0,2,4,6),

    μ₊ = −0.01671625,  v₊ = 0.04351535,
    μ₋ = +0.06615306,  v₋ = 0.18734730.

Its positive-majority mean crosses zero at b = A/B ≈ 0.596564. The fraction of plus records must therefore exceed about 79.83% to make a particular string's conditional mean negative. A bare majority is insufficient. In scaling.csv the weight_helpful column is the full-state weight of strings satisfying that inequality, rounded to twelve decimals. Zeros there can be rounding or numerical underflow.

For intuition, a product spin state has leading energy per record −J m²/2 − h√(1−m²). Minimization for h/J < 1 gives |m| ≈ √[1−(h/J)²]. This large-N estimate puts the crossover near h/J = 0.802566. We also solved the finite matrix and integrated the gravity equations. The rank 1 positive-majority case grew at 0.802 and contracted at 0.803. Near the crossover the spread can exceed the mean, so the small mean's sign alone is a weak guide to a single history.

## 5 · Numerical outcome and limitation

At N = 65,535, J = 1, h = 0.5 and rank 1, b₊ ≈ 0.866020. The table uses the fixed reference geometry for stress statistics. The final column gives the separate responding calculation.

| Source used | Mean | Standard deviation | Mean-source gravity |
|---|---:|---:|---|
| Independent records, all signs (J = 0, h = 1) | +0.024718 | 0.001337 | Rapid contraction |
| Interacting, both groups | +0.024718 | 0.035908 | Rapid contraction |
| Interacting, positive majority | −0.011165 | 0.000905 | Three grow |
| Interacting, negative majority | +0.060602 | 0.001649 | Rapid contraction |

In the positive group the ratio of standard deviation to absolute mean falls from 12.48 for the single positive record in Step 16 to 0.0810. The two preparations differ in record composition. On the calculated expanding trajectory, recomputing the quadratic observable with the evolving mode functions and weight dt/R_circle gave −0.01116497 and 0.00090476. These statistics still treat the metric trajectory as given. They omit fluctuations of gravity, local stress at other scales and the dynamics of the recording systems.

| Source for 118 starts | Three grow | Five grow | Seven grow | Nine grow | Rapid contraction |
|---|---:|---:|---:|---:|---:|
| Positive majority | 25 | 31 | 40 | 21 | 1 |
| Negative majority | 0 | 0 | 0 | 0 | 118 |
| All records | 0 | 0 | 0 | 0 | 118 |

The exception in the first row was rank 77 with fluxes (2,4,6,15). It required b > 0.86766 in the reference test, slightly above the actual value. In a separate RK45 check it reached three growing directions at h/J = 0.49 and contracted at 0.50. At 0.50 its stress spread was about 15.4 times the absolute mean. Counts of geometries are not cosmological probabilities.

## 6 · Can expansion start in the symmetric state?

Here the answer is **no for the unconditional mean stress**. The full symmetry forces the off-diagonal covariance to zero. The difference from vacuum Δ = Γ−𝟙 is a positive multiple of the identity. Therefore ρ+p = η u̇ᵀΔu̇ ≥ 0. The homogeneous equations imply

    d[(Σ hᵢ)/R_circle]/dt = −[Σ hᵢ² + (ρ+p)/2]/R_circle.

Starting from rest, the product of the four sphere radii cannot grow past its initial value under these conditions. No increase in N changes that sign. This conclusion is specific to this source and these gravitational equations.

For a broader statement on the fixed reference geometry, any time-reversal-even local second moment has zero QP covariance. When I = J_q, uncertainty gives ⟨Q²+P²⟩ ≥ 2 and hence ⟨S⟩ ≥ 0. In the homogeneous scalar reference problem I = J_q follows from the regular-mode cancellation derived in Step 13. The stronger evolving-geometry identity above only needs the explicit Δ of this construction.

A quantum state can contain both groups with no external person making a measurement. Treating one group as a separate classical spacetime requires an additional theory of records and gravity. Neither the group calculation nor the unconditional evolution proves that a particular observer would inhabit one of two universes. Nothing here selects an absolute time orientation, a thermodynamic arrow or exactly three large spatial dimensions.

## 7 · Reproduction

Use Python 3 with NumPy, SciPy and Matplotlib plus mpmath. In the extracted folder run the following in order. The last command is an optional Node.js display test. On a machine with multithreaded BLAS, setting OPENBLAS_NUM_THREADS=1 before running the Python scripts can reduce overhead.

    python collective.py
    python check.py
    python visualize.py
    node check.js

- pair.py, field.py and catalogue.csv carry over the local pair model, mode solver and 118 Step 15 geometries. The catalogue is ordered by decreasing product of squared sphere radii. The order is only a label here.
- collective.py integrates half-axis Hermite wavefunctions to obtain the density matrices and uses two additional field levels for the square of the quadratic observable. It writes scaling.csv (112 settings) and geometries.csv (118 positive-majority tests).
- gravity.py uses the Step 16 equations and adds three integrals on the responding geometry. The noise argument is the fraction (1−b)/2 in this application, with total η = 0.0001 and field mass squared 0.009137131379117905. Substituting the mean covariance is exact for the expectation of this quadratic source on a common metric. Each record group uses its own mean-source evolution. The equations do not simulate transitions between groups.
- Each input has R_circle = 1/√K and xᵢ = Rᵢ⁻² from the catalogue. All expansion rates start at zero. A common correction to x enforces the constraint. Put aᵢ = (nᵢ/3)², Θ = H + 2Σhᵢ, W = Σaᵢxᵢ² and L = (λ−W)/4 + (ρ−p)/8. Then Ḣ = L−ΘH, ḣᵢ = L+2aᵢxᵢ²−xᵢ−Θhᵢ and ü + Θu̇ + m_field²u = 0. The conserved mode difference has ρ and p equal to η/2 times the kinetic form u̇ᵀΔu̇ plus and minus the mass form m_field²uᵀΔu, respectively. Reference vacuum polarization and record energy are omitted.
- Runs stop at Θ = −2 or t = 700. Rapid contraction is a stopping criterion, not a singularity proof. Growth needs H > 10⁻⁵ and residuals below 10⁻⁶ for the rates, sphere curvatures, finite-radius equations, L−dH², ρ and p. A circle plus d_s growing spheres gives d = 1 + 2d_s.
- check.py writes checks.csv. It covers 236 negative-majority and full-state runs, 30 rank 1 comparisons and 21 RK45 checks. All 405 integrations had sampled constraint errors below 5.4 × 10⁻¹⁰. Full spin matrices up to N = 9 and the independent binomial law tested the folded solver. Maximum differences were below 1.6 × 10⁻¹⁴ per probability in the small matrices and 9.6 × 10⁻¹⁴ in summed absolute differences for the independent checks.
- In checks.csv, sector 1, −1 and 0 mean positive majority, negative majority and both. The lab uses precomputed values. check.js checked 454 display cases.

### Background reading

[Probing quantum criticality and symmetry breaking at the microscopic level](https://arxiv.org/abs/1905.00807) discusses an infinite-range quantum spin model with a transverse field and parity symmetry. [Hu and Verdaguer, Stochastic Gravity](https://doi.org/10.12942/lrr-2008-3) explains how metric fluctuations go beyond mean-field gravity. These works provide context for ingredients. They do not establish the cosmological record interaction or its consequences here.
