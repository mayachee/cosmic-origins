# Cosmic Origins 41 · Can reheating undo a matter preference?

Imagine two valleys. In one, a particle decay slightly favors matter. In the other, it favors antimatter. The field can settle into a valley during inflation. At high temperature the valleys can merge into a single minimum where the average preference vanishes. The key question is how many particles decay before that happens.

**Rapid equilibration at the plasma temperature fails this benchmark.** Even giving the field a head start of 1% of one parent lifetime leaves room for only about 1.36% of the required baryon excess. This limits production. It does not imply that a pre-existing excess disappears. The calculation leaves the actual rate of equilibration open.

![Two separate tests of the maximum net baryon excess as a fraction of the target](thermal-test.png)

## 1 · Matching the two earlier models

Use natural units and energies in GeV. Treat the bias field of Step 36 as the canonically normalized real spectator S of Step 40. This identification is a hypothesis. Once the rolling field's contribution has decayed, take

    V₀(S) = −M²S²/2 + λS⁴/4
    H = 0.495158,    M = 8H = 3.96126,    λ = 0.01,    f = M/√λ = 39.6126.

In a thermal population of this field at temperature Tₛ, retain the leading bosonic correction Tₛ² V₀″(S)/24 from [Quirós, Eq. 174](https://arxiv.org/pdf/hep-ph/9901312#page=37). Dropping a constant gives

    m_eff²(0) = −M² + λTₛ²/4
    Tₛ,c = 2M/√λ ≈ 79.2 GeV
    |S_min|/f = √max[0, 1 − (Tₛ/Tₛ,c)²].

This is a leading mean-field estimate. It neglects other thermal masses, higher orders and critical dynamics. Self-interactions alone do not establish thermal contact with the plasma. At equal temperatures the field would regain its nonzero equilibrium minima as the bath cools below about 79 GeV. That is far below the plasma transition temperature of 1.316 million GeV needed in Step 36. It is even below the Standard Model sphaleron freeze-out estimate of [131.7 ± 2.3 GeV](https://arxiv.org/abs/1404.3565) for standard expansion. Those processes convert part of a lepton excess into baryons.

## 2 · An upper bound that allows for delayed equilibration

The Step 33 background has decay scale 10⁶ GeV, parent mass 10¹² GeV, decay width Γ = 1.41822 × 10⁻⁶ GeV and peak temperature 1.484 × 10⁷ GeV. Use u = Γt. The fraction of parents decaying in du is exp(−u) du. The comoving parent count divided by final entropy is Y_N = 7.04399 × 10⁻⁷.

Keep Step 36's illustrative equal lepton and dark charge sources ε_L = ε_D = ε₀ S/f in the slowly varying approximation, based on [Falkowski, Ruderman and Volansky, Eqs. 2.3–2.4](https://arxiv.org/pdf/1101.4936#page=8). Take h = k = 0.40/√2 and M₁/M₂ = 0.1. Then

    ε₀ = 3/(32π) × 0.1 × 0.40² = 4.77465 × 10⁻⁴
    c = 28/79,   Y_B,target = 8.69818 × 10⁻¹¹
    R = c Y_N ε₀ / Y_B,target = 1.370448.

A yield is a net number density divided by entropy density. Use Y_B = −c Y_L and Y_D = Y_L with no later washout, transfer or extra entropy. The negative-S branch favors positive baryons. The dark yield measures charge only. The mass, stability and symmetric component of dark matter still need separate calculations. The assumed constant conversion overcredits very late decays.

Suppose the mean source vanishes throughout 0.01 ≤ u ≤ 50. For example, let the field reach equilibrium with the plasma by u = 0.01 and stay there. The bath stays above 100,000 GeV throughout this interval. Allow the strongest favorable source, |ε| ≤ ε₀, at **all** other times. Integrating the decay weights gives

    F ≤ 1 − exp(−0.01) + exp(−50) ≈ 0.00995017
    |Y_B|/Y_B,target ≤ R F ≈ 0.0136362
    |Y_B| ≤ 1.187 × 10⁻¹²,    |Y_D| ≤ 3.347 × 10⁻¹².

No assumption about the sign after cooling improves this bound. In the sudden-loss model on the left of the figure, full bias lasts until u_loss and never returns. Reaching the target requires u_loss ≥ −ln(1−1/R) = 1.30818. The formal instantaneous heating crossing in results.txt extrapolates a thermal bath to extremely early times. The delayed bound above avoids that extrapolation.

## 3 · Two ways to change the assumptions

**A cooler sector.** Keep the same expansion history and assume a constant ratio ξ = Tₛ/T. Take instantaneous tracking with perfect recovery of the favorable sign whenever minima return. The right panel shows the optimistic maximum in that approximation,

    |Y_B|/Y_B,target ≤ R ∫ exp(−u) √max[0, 1 − (ξT(u)/Tₛ,c)²] du.

The limits are zero to infinity. The tabulation covers 10⁻¹¹ to 50 lifetimes, omitting less than 1.1 × 10⁻¹¹ in decay weight. The threshold calculation was repeated by evolving the background and source simultaneously in log scale factor, neglecting negligible spatial curvature. The two estimates of ξ agree to better than one part per million.

| Field temperature / plasma temperature | Maximum share of target |
|---:|---:|
| 0.00001 | 136.1% |
| 0.0000602191 | 100.0% |
| 0.0001 | 48.5% |

To reach the target requires ξ ≤ 6.022 × 10⁻⁵ in this model. To avoid restoration even at the peak requires ξ < 5.340 × 10⁻⁶. These are distinct tests. A cooler field may still receive mass corrections from the visible bath. The fixed temperature ratio, perfect recovery and unmodified radiation content are assumptions. A value above 100% overshoots in a uniform favorable region. Fitting ξ to the target does not predict it.

**Slow relaxation.** In a separate model, assume S(u)/f starts at ±1 and decays as exp(−ru), where r is the relaxation rate divided by Γ. With b = 2p_negative − 1, use the Step 40 fraction of negative sites at six e-folds to extrapolate the initial cold signs. Integration gives

    Y_B/Y_B,target = R b/(1+r),    Y_D = −Y_N ε₀ b/(1+r).

Even with b = 1, the rate must be at most 0.37045 Γ, or 5.25 × 10⁻⁷ GeV. Of 160 finite grids, 47 have only favorable sites, 44 only unfavorable sites and 69 have both. At r = 0, 59 reach or exceed the positive target. At r = 1, none do. These are sample counts. Equal weighting of 257 sites per sphere and extrapolation to cold minima omit wall motion and possible changes in sign. The two tests in this section are alternatives.

## 4 · A check on late inflationary fluctuations

Inside one settled region, approximate the curvature by m² = 2M² = 128H² in de Sitter space. For q = k_mode/(aH) and w = √(2k_mode³) δS_k/(H q^(3/2)), primes denoting e-fold derivatives, solve

    w″ + (q² + 128 − 9/4) w = 0
    σ² = H²/(4π²) ∫ q³ |w|² d ln q.

Include modes crossing the Hubble scale from e-fold 6 to 46.5583, with final q between exp(−40.5583) and 1. Start each in an adiabatic state at q = 50, 100, 200 or 400. The normalized Wronskian stays within 2 × 10⁻⁷ of unity. Independent integration of the positive-frequency Hankel solution extending the lower limit to zero gives σ ≈ 0.01357 GeV, or 0.0343% of f. Freezing the curvature at the slightly smaller e-fold 6 value gives 0.01379 GeV. This limited-band variance does not measure flip probability or describe nonlinear domain boundaries.

## 5 · The next microscopic test

The Step 36 background coupling y₂ = h + i k S/f has inverse slope f/k ≈ 140 GeV. If applied literally to a local Yukawa vertex with a dynamical S, the extra scalar gives a dimension-five operator. Its naive dimensionless strength kE/f at E = M₁ is about 7.1 × 10⁹. This is a warning about extrapolating a perturbative contact interaction to the heavy-particle scale. The inverse slope alone is not an exact cutoff. A high-energy model must specify how the coupling arises, then compute production of S quanta, thermal corrections and relaxation together. A symmetric model also still admits the opposite sign.

## Reproduce the tests

Use Python 3 with NumPy, SciPy, mpmath and Matplotlib. Tested versions are 2.3.5, 1.17.0, 1.3.0 and 3.10.8 respectively. Run from the extracted directory.

```sh
export OPENBLAS_NUM_THREADS=1
python heat.py > results.txt
python modes.py > modes.txt
python verify.py > checks.txt
python plot.py
```

The archive includes Step 33's reheating.py and history.csv, plus Step 40's trials.csv as fixed inputs. Running reheating.py separately regenerates the history. The original three-dimensional simulation is outside this package. The scans in temperature.csv and trial-yields.csv use the same normalization. The numerical checks establish consistency of these conditional calculations. They do not establish that this mechanism occurred in nature.
