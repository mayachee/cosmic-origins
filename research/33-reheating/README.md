# Cosmic Origins 33 · Can reheating supply the missing matter?

**A new source filling the expanding volume can supply enough particles in this model. Equal dark and visible B − L excesses then force a dark mass at or below about 1.8 GeV.** The upper limit depends on which charge the source produces. Neither a particle mass nor the existence of a bounce has been measured here.

![Reheating and the minimum density](reheating-test.png)

Open **reheating-lab.html** offline. In panel 2, select one dark particle per baryon to recover Step 32. Panel 3 always returns to equal dark and B − L charges regardless of panel 2.

## 1 · Why a shared origin changes the mass estimate

Take 79 units of visible baryon number minus lepton number (B − L) and 79 units of positive dark charge. In the equilibrium approximation, hot electroweak reactions redistribute the visible excess into 28 baryons and −51 units of lepton number, leaving B − L unchanged. The dark excess remains 79. Every annihilation removes one dark particle and one antiparticle. It can never remove those last 79 unpaired particles. These numbers illustrate averages over a large volume.

Write Y = n/s for number per unit thermal entropy and use natural units. The baryon yield counts net baryons. Let r be the surviving net dark yield divided by the B − L yield at conversion, normalized to the same final comoving entropy. Assume a single stable dark species of unit charge, the same mass for both signs, no late baryon creation and no later change of net dark charge. With c = 28/79,

    Y_B = c Y_(B−L)                 Δ = Y_+ − Y_− = r Y_B / c
    R = ρ_dark / ρ_baryon = m_D (Δ + 2Y_−) / (m_p Y_B)
    R ≥ m_D r / (m_p c)           since Y_− ≥ 0
    m_D ≤ c m_p R / r             for r > 0.

This inequality is exact for the stated counting assumptions. For central Planck base ΛCDM densities R = 0.120/0.0224 ≈ 5.357 and m_p = 0.938272 GeV as a proxy for mean mass per baryon, m₀ = m_p R ≈ 5.02646 GeV. For r = 1 the ceiling is 1.78153 GeV. The old m₀ gives a minimum ratio of 15.115, or 2.82 times the target. Changing expansion or the common decay bias cannot undo the excess.

At m_D = m₀, matching the target requires r ≤ 28/79. Equality requires no residual pairs. A smaller r needs a nonzero pair population. Independent direct production of one net baryon per dark charge after sphalerons stop also recovers Step 32's counting. Either change needs its own mechanism. No single mass follows from the words “shared origin.”

### Where 28/79 comes from

In the symmetric-phase, small-chemical-potential approximation, use common generation potentials q, u, d, ℓ, e and Higgs potential h_H. The Standard Model has three families and one Higgs doublet. Assume equilibrated Yukawa reactions, active electroweak sphalerons, hypercharge neutrality and a hypercharge-neutral dark sector with no net-charge exchange.

    u = q + h_H,   d = q − h_H,   e = ℓ − h_H
    3q + ℓ = 0,    3(q + 2u − d − ℓ − e) + 2h_H = 0.
    ℓ = −3q,       h_H = −12q/7
    B = 3(2q + u + d) = 12q,       L = 3(2ℓ + e) = 9ℓ − 3h_H
    B / (B − L) = 28/79.

The coefficient describes an equilibrium epoch before freeze-out. It need not apply at the moment of production. Standard expansion gives sphaleron freeze-out near 132 GeV. A precise calculation needs temperature-dependent susceptibilities and reaction rates across the electroweak crossover. A 1% change of the coefficient alone moves the ceiling by about 18 MeV. The final digits below are for reproducing the calculation.

## 2 · Where the new particles come from

Step 32 found a shortfall in the total number from the earlier source. Stretching space dilutes a fixed number. This extension explicitly adds a vacuum stage followed by a new decaying energy reservoir throughout space. It retains the rescaled geometry at the earlier endpoint η = 10, with a_i = √26 × 2/m₀ ≈ 2.029 GeV⁻¹. The new daughter mass is independent of this inherited length. A new stage replaces the earlier continuation. The old order-one population is negligible.

Take a closed spatial three-sphere with volume 2π²a³. Use reduced Planck mass M = 2.435 × 10¹⁸ GeV. For N e-folds prescribe a constant vacuum density ρ_i = 3M²H_I² with H_I = √[1+(2.5/26)²]/a_i. The actual expansion rate obeys H² = H_I² − 1/a². Energy in the growing volume obeys d(ρV) = −p dV with p = −ρ. At a_e = a_i exp(N) transfer that density to a pressureless reservoir X of effective mass 10¹² GeV, as for a coherently oscillating field. The transitions preserve density and expansion rate but change pressure by prescription. No dynamics for starting or ending inflation are derived.

Take a constant decay width Γ = √(C/3) T_R²/M, C = π²g/30, g = 108.75 (106.75 visible plus two dark scalar degrees of freedom). T_R labels the width. Assume rapid thermalization, negligible washout, and mean charge ε in each sector per decay for r = 1. ε is an input. No microscopic CP-violating interaction has been derived. The model generates its excess during reheating, after vacuum expansion. It does not calculate quantum production during inflation.

For u = Γt measured from the start of reheating, y = a/a_e, z = ρ_R y⁴/ρ_i and initial (y,z) = (1,0), solve

    ρ_X = ρ_i exp(−u)/y³
    dy/du = (H_I/Γ) √[exp(−u)/y + z/y² − (a_e H_I)⁻²]
    dz/du = y exp(−u)
    T = (ρ_i z/C)^(1/4)/y.

At u = 50 less than 2 × 10⁻²² of the original comoving reservoir remains. Thermal entropy per unit physical volume at the end of inflation is s_e = (4/3) C^(1/4) (ρ_i z_final)^(3/4). Total entropy S = 2π²a_e³ s_e, parent yield Y_X = ρ_i/(m_X s_e), baryon yield Y_B = c ε Y_X. Spatial curvature during reheating is negligible across the slider range. We integrate at N = 50 and rescale S by exp[3(N−50)]. The separate curvature check reruns the full equations at fitted N.

### What is fitted and what follows

Use h = 0.674, T₀ = 2.72548 K and s₀ = (2π²/45)(43/11)T₀³ for thermal photons and standard neutrinos in the instantaneous-decoupling approximation. The target Y_B = 3M²H₀²Ω_b/(m_p s₀) ≈ 8.70 × 10⁻¹¹. Assume no additional entropy production after reheating. Then a₀ = a_e(s_e/s₀)^(1/3) and |Ωₖ| = 1/(a₀H₀)². This is a consistency check using today's inputs. The absolute entropy of an entire closed universe is unknown.

| Reference calculation | Value | Role |
|---|---:|---|
| Width scale T_R | 10⁶ GeV | Chosen |
| Peak bath temperature | 1.48 × 10⁷ GeV | Calculated |
| Temperature at equal reservoir and radiation density | 6.40 × 10⁵ GeV | Calculated |
| Parent decays per unit entropy | 7.04 × 10⁻⁷ | Calculated |
| Net B − L bias per decay ε | 3.484 × 10⁻⁴ | Fitted to baryon yield |
| Expansion N | 46.558 e-folds | Fitted to illustrative absolute curvature 0.001 |
| Thermal entropy of whole three-sphere | 4.67 × 10⁹³ in units of k_B | Depends on chosen size |
| Net baryons of whole three-sphere | 4.06 × 10⁸³ | Depends on size and fitted bias |
| Net baryons in one present Hubble sphere | 2.72 × 10⁷⁸ | From present inputs and volume 4π/(3H₀³) |

The reference bias is roughly one excess unit per 2,870 decays. This demonstrates a sufficient number budget conditional on new physics. It does not independently predict the baryon abundance or today's temperature.

## 3 · Can leftover pairs survive the microwave background test?

For r = 1 and fixed observed R, the fraction of dark mass in pairs must be F = 2Y_−/(Δ + 2Y_−) = 1 − m_D/(c m₀). To estimate an annihilation rate for each F, assume a complex scalar once in thermal equilibrium, single state per sign, constant s-wave annihilation and radiation domination through freeze-out. The pressure is an illustrative smooth function of temperature in GeV,

    p = π²T⁴ g_p/90
    g_p = 10.75 + 51/[1+(T_c/T)⁴] + 24.5/[1+(1.5/T)³]
    s = dp/dT,   ρ = Ts − p,   H = √(ρ/3)/M,   D = (d ln s/d ln T)/3.

This late bath approximation neglects dark backreaction, detailed hadron thermodynamics and late changes in relativistic species. For x = m_D/T, use Maxwell–Boltzmann equilibrium, with K₂ a modified Bessel function,

    Y_eq = m_D³ K₂(x)/(2π²x s)
    dY_−/d ln x = −D s ⟨σv⟩/H × [Y_−(Y_− + Δ) − Y_eq²].

Initialize in chemical equilibrium at x = 5, integrate to 90, then evolve Y_−/Y_+ with inverse production neglected by multiplying by exp[−Δ ⟨σv⟩ ∫₀^(m_D/90) D s/(HT) dT]. Treat the residual pairs as frozen by recombination. Fit the rate separately for each trial mass and pressure midpoint to reproduce R.

Each annihilation releases about 2m_D and the event rate per volume is ⟨σv⟩ n_+ n_−. Dividing deposited power by the square of total dark mass density gives the effective parameter in the Planck convention,

    p_ann = f_eff ⟨σv⟩/m_D × 2n_+ n_−/(n_+ + n_−)²
          = f_eff ⟨σv⟩/m_D × F(1 − F/2).

Compare with Planck 2018 Eq. 89c, p_ann < 3.2 × 10⁻²⁸ cm³/s/GeV at 95% confidence. This assumes the same rate at recombination and an applicable effective deposition history. Set f_eff = 0.30 for illustration and T_c = 0.17 GeV.

| Mass (GeV) | Mass in pairs | Fitted ⟨σv⟩ (cm³/s) | p_ann (cm³/s/GeV) | Comparison |
|---|---:|---:|---:|---|
| 1.75 | 1.770% | 2.17 × 10⁻²⁵ | 6.52 × 10⁻²⁸ | Above limit |
| 1.78 | 0.0858% | 3.61 × 10⁻²⁵ | 5.21 × 10⁻²⁹ | Below limit |

The heavier example needs fewer pairs and therefore has fewer opportunities to annihilate at recombination, despite its larger fitted rate. At 1.75 GeV the efficiency would have to fall below about 0.147 to pass this comparison. These examples illustrate sensitivity. The difference between 1.75 and 1.78 GeV cannot establish a precise allowed mass window. An actual channel determines f_eff and possible velocity dependence. A candidate must also satisfy laboratory, cosmological and structure constraints.

## 4 · Reproduce and challenge the calculation

Run inside this folder with Python 3, NumPy, SciPy, Matplotlib and Node.js.

```sh
python reheating.py > results.txt
python relic.py > relic-results.txt
python constraints.py > matched.txt
python verify.py > checks.txt
python visual.py
node check.js > lab-checks.txt
```

The CSV files contain the reference time series, 41 histories, 168 rate trials and 27 matched examples. The verification code independently integrates five histories using log scale factor, rechecks nine relic examples in inverse temperature and tests the inequality over the rate grid. See checks.txt for numerical discrepancies. The JavaScript tests use simulated controls. Browser rendering was not tested. The PNG was inspected separately.

**The next decisive test** is to specify interactions for X that produce ε while tracking reverse reactions that erase the asymmetry. The same theory would need to conserve the desired dark charge, predict the annihilation channel and avoid excessive washout. If the surviving bias is too small, this construction fails even when the mass bound is satisfied.

### References

- [Planck 2018 VI, cosmological parameters](https://arxiv.org/abs/1807.06209) and [energy injection bound, Eq. 89c](https://arxiv.org/pdf/1807.06209#page=60).
- [Fixsen, The Temperature of the Cosmic Microwave Background](https://arxiv.org/abs/0911.1955).
- [Equilibrium sphaleron conversion, section around page 13](https://arxiv.org/pdf/2111.08034#page=13) and [D’Onofrio, Rummukainen and Tranberg, sphaleron freeze-out](https://arxiv.org/abs/1404.3565).
- [Giudice, Kolb and Riotto, reheating and maximum temperature](https://arxiv.org/abs/hep-ph/0005123).
- [Iminniyaz, Drees and Chen, asymmetric relic abundance](https://arxiv.org/abs/1104.5548).

The piecewise background, smooth bath approximation and numerical examples are choices for this exercise. The references provide the physical framework and observational inputs.
