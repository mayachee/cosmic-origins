# Cosmic Origins · From reheating to a possible origin of the matter excess

**Steps 33–36** explore whether a single source could leave both ordinary and dark matter. The vacuum calculation produces two equally allowed signs for the bias. The sign and magnitude of our universe's excess remain unexplained.

[Step 33](#step-33) · [Step 34](#step-34) · [Step 35](#step-35) · [Step 36](#step-36) · [Illustrations](#illustrations)

[Download the complete research project](cosmic-origins-33-36.zip) with all Python and JavaScript code, tests, data, figures and notes. Extract the ZIP first, then open research/README.md. Paths in reproduction instructions are relative to each step's folder in the archive. The [offline calculator](reheating-lab.html) can also be downloaded separately.

## Illustrations

| Reheating · Artist’s impression | Why an excess survives |
|---|---|
| ![Reheating](01-reheating.png) | ![Annihilation](02-pairs.png) |
| **Charge counting** | **Mass budget** |
| ![Charge counting](03-charges.png) | ![Mass budget](04-mass.png) |

![The assumed decay bias](05-bias.png)


## Step 33

### Can reheating supply the missing matter?

**A new source filling the expanding volume can supply enough particles in this model. Equal dark and visible B − L excesses then force a dark mass at or below about 1.8 GeV.** The upper limit depends on which charge the source produces. Neither a particle mass nor the existence of a bounce has been measured here.

![Reheating and the minimum density](reheating-test.png)

Open **reheating-lab.html** offline. In panel 2, select one dark particle per baryon to recover Step 32. Panel 3 always returns to equal dark and B − L charges regardless of panel 2.

### 1 · Why a shared origin changes the mass estimate

Take 79 units of visible baryon number minus lepton number (B − L) and 79 units of positive dark charge. In the equilibrium approximation, hot electroweak reactions redistribute the visible excess into 28 baryons and −51 units of lepton number, leaving B − L unchanged. The dark excess remains 79. Every annihilation removes one dark particle and one antiparticle. It can never remove those last 79 unpaired particles. These numbers illustrate averages over a large volume.

Write Y = n/s for number per unit thermal entropy and use natural units. The baryon yield counts net baryons. Let r be the surviving net dark yield divided by the B − L yield at conversion, normalized to the same final comoving entropy. Assume a single stable dark species of unit charge, the same mass for both signs, no late baryon creation and no later change of net dark charge. With c = 28/79,

    Y_B = c Y_(B−L)                 Δ = Y_+ − Y_− = r Y_B / c
    R = ρ_dark / ρ_baryon = m_D (Δ + 2Y_−) / (m_p Y_B)
    R ≥ m_D r / (m_p c)           since Y_− ≥ 0
    m_D ≤ c m_p R / r             for r > 0.

This inequality is exact for the stated counting assumptions. For central Planck base ΛCDM densities R = 0.120/0.0224 ≈ 5.357 and m_p = 0.938272 GeV as a proxy for mean mass per baryon, m₀ = m_p R ≈ 5.02646 GeV. For r = 1 the ceiling is 1.78153 GeV. The old m₀ gives a minimum ratio of 15.115, or 2.82 times the target. Changing expansion or the common decay bias cannot undo the excess.

At m_D = m₀, matching the target requires r ≤ 28/79. Equality requires no residual pairs. A smaller r needs a nonzero pair population. Independent direct production of one net baryon per dark charge after sphalerons stop also recovers Step 32's counting. Either change needs its own mechanism. No single mass follows from the words “shared origin.”

#### Where 28/79 comes from

In the symmetric-phase, small-chemical-potential approximation, use common generation potentials q, u, d, ℓ, e and Higgs potential h_H. The Standard Model has three families and one Higgs doublet. Assume equilibrated Yukawa reactions, active electroweak sphalerons, hypercharge neutrality and a hypercharge-neutral dark sector with no net-charge exchange.

    u = q + h_H,   d = q − h_H,   e = ℓ − h_H
    3q + ℓ = 0,    3(q + 2u − d − ℓ − e) + 2h_H = 0.
    ℓ = −3q,       h_H = −12q/7
    B = 3(2q + u + d) = 12q,       L = 3(2ℓ + e) = 9ℓ − 3h_H
    B / (B − L) = 28/79.

The coefficient describes an equilibrium epoch before freeze-out. It need not apply at the moment of production. Standard expansion gives sphaleron freeze-out near 132 GeV. A precise calculation needs temperature-dependent susceptibilities and reaction rates across the electroweak crossover. A 1% change of the coefficient alone moves the ceiling by about 18 MeV. The final digits below are for reproducing the calculation.

### 2 · Where the new particles come from

Step 32 found a shortfall in the total number from the earlier source. Stretching space dilutes a fixed number. This extension explicitly adds a vacuum stage followed by a new decaying energy reservoir throughout space. It retains the rescaled geometry at the earlier endpoint η = 10, with a_i = √26 × 2/m₀ ≈ 2.029 GeV⁻¹. The new daughter mass is independent of this inherited length. A new stage replaces the earlier continuation. The old order-one population is negligible.

Take a closed spatial three-sphere with volume 2π²a³. Use reduced Planck mass M = 2.435 × 10¹⁸ GeV. For N e-folds prescribe a constant vacuum density ρ_i = 3M²H_I² with H_I = √[1+(2.5/26)²]/a_i. The actual expansion rate obeys H² = H_I² − 1/a². Energy in the growing volume obeys d(ρV) = −p dV with p = −ρ. At a_e = a_i exp(N) transfer that density to a pressureless reservoir X of effective mass 10¹² GeV, as for a coherently oscillating field. The transitions preserve density and expansion rate but change pressure by prescription. No dynamics for starting or ending inflation are derived.

Take a constant decay width Γ = √(C/3) T_R²/M, C = π²g/30, g = 108.75 (106.75 visible plus two dark scalar degrees of freedom). T_R labels the width. Assume rapid thermalization, negligible washout, and mean charge ε in each sector per decay for r = 1. ε is an input. No microscopic CP-violating interaction has been derived. The model generates its excess during reheating, after vacuum expansion. It does not calculate quantum production during inflation.

For u = Γt measured from the start of reheating, y = a/a_e, z = ρ_R y⁴/ρ_i and initial (y,z) = (1,0), solve

    ρ_X = ρ_i exp(−u)/y³
    dy/du = (H_I/Γ) √[exp(−u)/y + z/y² − (a_e H_I)⁻²]
    dz/du = y exp(−u)
    T = (ρ_i z/C)^(1/4)/y.

At u = 50 less than 2 × 10⁻²² of the original comoving reservoir remains. Thermal entropy per unit physical volume at the end of inflation is s_e = (4/3) C^(1/4) (ρ_i z_final)^(3/4). Total entropy S = 2π²a_e³ s_e, parent yield Y_X = ρ_i/(m_X s_e), baryon yield Y_B = c ε Y_X. Spatial curvature during reheating is negligible across the slider range. We integrate at N = 50 and rescale S by exp[3(N−50)]. The separate curvature check reruns the full equations at fitted N.

#### What is fitted and what follows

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

### 3 · Can leftover pairs survive the microwave background test?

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

### 4 · Reproduce and challenge the calculation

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

#### References

- [Planck 2018 VI, cosmological parameters](https://arxiv.org/abs/1807.06209) and [energy injection bound, Eq. 89c](https://arxiv.org/pdf/1807.06209#page=60).
- [Fixsen, The Temperature of the Cosmic Microwave Background](https://arxiv.org/abs/0911.1955).
- [Equilibrium sphaleron conversion, section around page 13](https://arxiv.org/pdf/2111.08034#page=13) and [D’Onofrio, Rummukainen and Tranberg, sphaleron freeze-out](https://arxiv.org/abs/1404.3565).
- [Giudice, Kolb and Riotto, reheating and maximum temperature](https://arxiv.org/abs/hep-ph/0005123).
- [Iminniyaz, Drees and Chen, asymmetric relic abundance](https://arxiv.org/abs/1104.5548).

The piecewise background, smooth bath approximation and numerical examples are choices for this exercise. The references provide the physical framework and observational inputs.


## Step 34

### Can minimal leptogenesis supply the required bias?

Identify the effective pressureless parent of Step 33 with a nonthermal population of the lightest heavy Majorana neutrino. This test changes the particle interpretation while holding the Step 33 reheating history fixed. Assume hierarchical masses, three heavy neutrinos, a single total asymmetry dominated by the lightest state and no differential flavour effects, resonant enhancement or erasure. For a best case, use the [Davidson–Ibarra bound, Eq. 1.34](https://arxiv.org/pdf/1301.3062#page=10) in the nonsupersymmetric type-I seesaw.

    |ε₁| ≤ 3 M₁ (m_heaviest − m_lightest) / (16π v²)

For M₁ = 10¹² GeV, v = 174 GeV and an illustrative light-neutrino mass difference of 0.05 eV, the ceiling is 9.86 × 10⁻⁵. Step 33 needed 3.48 × 10⁻⁴ per decay at a decay scale of 10⁶ GeV. The maximum is about 28.3% of the target. The bound alone cannot establish that any particular model attains it.

Multiplying by the [Step 33](#step-33) parent yield and 28/79, the upper limit on the net baryon yield first reaches the target near 3.53 × 10⁶ GeV as the decay scale varies. This scale labels the decay rate. It differs from the peak plasma temperature. Changing the lifetime changes the underlying couplings, so this is only an optimistic necessary condition in this test. It does not establish a viable neutrino spectrum or a common dark source.

Run `python bound.py` with NumPy and SciPy. The [next calculation](#step-35) adds a dark decay channel and changes the loop amplitudes and width. This temperature threshold does not automatically carry over.


## Step 35

### Can symmetry predict the bias?

**An exchange symmetry in the decay interactions fixes the ratio of the two source asymmetries whenever they are nonzero. It leaves the absolute bias undetermined.** This is a counterexample to sufficiency of this symmetry alone. Stronger theories remain possible.

![Bias as a function of phase](symmetry-test.png)

### 1. A shared source

Use the simplified two-sector model of [Falkowski, Ruderman and Volansky, Eqs. 2.1–2.5](https://arxiv.org/pdf/1101.4936#page=8). Two heavy Majorana fermions N₁ and N₂ couple to a visible lepton and scalar via yᵢ and to a dark fermion and scalar via λᵢ. A population of N₁ particles decays down either channel. The same parent population can seed both excesses. A single decay need not create both. Interference with a quantum correction involving N₂ makes a difference between particle and antiparticle rates possible. Each ε is a difference of partial widths divided by the total decay width.

Use the leading expression for M₁ much smaller than M₂. Choose positive real y₁ and λ₁. Set u = y₁ |y₂|, w = λ₁ |λ₂|, p = arg y₂ and q = arg λ₂. In the sign convention of the calculation,

    K = (M₁/M₂) / [16π (y₁² + λ₁²)]
    ε_L = K [2u² sin(2p) + uw sin(p + q)]
    ε_D = K [2w² sin(2q) + uw sin(p + q)].

Impose exchange of the two decay channels, with identical kinematics and multiplicities in this toy interaction. Take y₁ = λ₁ = a and y₂ = λ₂ = g exp(iθ). This is an assumption about the decay sector. The real Standard Model distinguishes the sectors through gauge interactions. An exact exchange symmetry of a full theory would need further fields or structure.

### 2. A proof by varying one coupling

Substitution gives two identical sources,

    ε_L = ε_D = [3/(32π)] (M₁/M₂) g² sin(2θ).

The common first coupling a cancels. For any positive common rescaling g → t g within perturbation theory, the two sources still obey exchange symmetry and each is multiplied by t² at this order. Even a separate rule fixing θ = 45° would leave g and the heavy mass ratio free. Exchange alone allows θ = 0° and therefore zero asymmetry. Reversing θ preserves exchange and reverses both signs. The 45° choice is a diagnostic maximum, not a prediction. A CP invariant vacuum would give no CP-odd decay bias.

For M₂ = 10 M₁, the two positive magnitudes at 45° are 1.19 × 10⁻⁴ for g = 0.20 and 4.77 × 10⁻⁴ for g = 0.40. Higher-order corrections in the mass ratio and coupling are omitted. The plotted positive magnitudes compare with an absolute target. With zero initial baryon number, a positive lepton source produces negative B − L. The observed positive baryon sign requires choosing the opposite lepton sign in this convention. No sign preference has been derived.

### 3. Comparing to Step 33

Take the previous fixed parent yield Y_N = 7.0439864 × 10⁻⁷ per unit entropy. Assume one N₁ decay per counted parent, visible conversion c = 28/79, no other baryon source, and no washout or later dilution. The required source magnitude is

    |ε_L| = |Y_B|/(c Y_N) = 3.4840051 × 10⁻⁴.

If the Step 33 reservoir is interpreted as pressureless nonthermal N₁ particles, the toy width Γ₁ = a² M₁/(8π) at M₁ = 10¹² GeV implies a ≈ 5.97 × 10⁻⁹. Even fixing the lifetime this way does not fix g. Holding the yield fixed is an illustrative comparison, without recalculating the bath, degrees of freedom or production of N₁. The old reservoir was an effective source. This toy model changes the microscopic interpretation and the dark particle spin.

The exact condition in this leading approximation is

    g² (M₁/M₂) |sin(2θ)| = (32π/3) |ε_L| ≈ 0.01168.

At the assumed mass ratio this means g ≥ 0.342 approximately, with the minimum reached at maximal phase factor. This value is inferred from the target. For g = 0.40 the same target can be obtained near phase magnitude 23.43° or 66.57°. The measurements would constrain a combination of inputs.

### 4. What survives?

If net visible and dark charges survive with respective efficiencies η_L and η_D and there is no transfer between sectors, the late absolute dark-to-baryon number ratio is (79/28) η_D/η_L. Thus the 1.78 GeV ceiling from Step 33 scales by η_L/η_D at fixed observed mass density ratio. Efficiencies require dynamical calculations. Transfer reactions can even invalidate this two-efficiency description.

The Step 34 temperature estimate used the [minimal hierarchical Davidson–Ibarra bound](https://arxiv.org/pdf/1301.3062#page=10) and a specific parent yield. Adding a dark decay channel changes the total width and the loop terms. The old numerical threshold cannot be assumed in this model. This exercise does not calculate a new universal temperature threshold.

A physical prediction still requires an independently constrained coupling and mass spectrum, a source of CP violation with a definite sign, a realistic neutrino sector, coupled evolution of the charges and a stable dark relic. None has been established by the symmetry test.

### Reproduction

Run `python symmetry.py` with NumPy and Matplotlib. The script generates the graph and phase-scan.csv, using four coupling values at 361 phase points each. It checks the unsimplified formula against the exchange result, sign reversal, cancellation of the first common coupling and quadratic scaling. See results.txt. These are mathematical checks of a model, not independent experimental measurements.


## Step 36

### Can the vacuum choose the CP phase?

**A field can select a nonzero phase locally, even when the underlying equations treat matter and antimatter symmetrically. The two lowest-energy states give opposite biases. The model predicts neither which one we occupy nor the absolute bias from symmetry alone.**

![Equal-depth minima and the fraction of the required excess](vacuum.png)

Imagine a ball balanced on a hill between two identical valleys. Cooling changes the shape of the hill. Once the ball settles into a valley it has a definite location, but neither valley is lower. The two valleys in the diagram make opposite predictions about which kind of matter survives. The analogy illustrates the choices. The calculation assumes the field tracks a minimum and does not simulate its motion.

### 1 · From a symmetric potential to a sign

CP combines particle–antiparticle exchange with a spatial reflection. Introduce a real field S that changes sign under CP. Write s = S/f for the field in units of its cold vacuum magnitude f. Take the following illustrative effective potential, with positive energy scale V₀ and critical temperature T_c.

    V(s,T) / V₀ = (s² − 1)² + 2 (T/T_c)² s²

The potential is even in s. Differentiating with respect to s gives

    V′/V₀ = 4s [s² − 1 + (T/T_c)²]
    V″/V₀ = 4 [3s² − 1 + (T/T_c)²].

Above T_c the sole minimum is s = 0. At equality it is quartic. Below T_c two minima appear at s = ±√[1 − (T/T_c)²], with identical potential and positive curvature. At zero temperature they become ±1. This is a mean-field example of spontaneous symmetry breaking. It does not derive the potential from a microscopic theory.

### 2 · How a phase enters the decay

Keep the simplified equal visible and dark channels of [Step 35](#step-35). In a real positive heavy-mass basis, take a real nonzero common first coupling a and a field-dependent second coupling

    y₂(s) = λ₂(s) = h + i k s,   with h and k real.

The transformation s → −s sends the coupling to its complex conjugate. The assumed interaction with its Hermitian conjugate is CP symmetric before selecting a vacuum. With distinct positive Majorana masses, a useful CP-odd test in this basis is Im[(Y†Y)₁₂²] = 8 a² h k s for the two identical rows of Y. It vanishes at s = 0 and changes sign between branches. A complex number alone would not establish physical CP violation.

Applying the [two-sector source formula, Eqs. 2.3–2.4](https://arxiv.org/pdf/1101.4936#page=8) to a slowly varying background gives

    ε_L = ε_D = C Im[(h + i k s)²] = 2 C h k s
    C = (3/32π) (M₁/M₂).

Both sources vanish when h or k is zero even in the broken phase. The cold phase is ±arctan(k/h) for positive h and k. Only the added choice h = k produces ±45°. Changing k/h changes the angle while preserving CP in the underlying interaction. Changing both couplings together changes the bias without changing the angle.

In our convention a positive lepton source gives negative B − L, so the negative-s branch favors ordinary baryons for h,k > 0. This is a label for the plotted signs. Equal source magnitudes need not survive subsequent charge transfer, washout or dark oscillations.

### 3 · Does the transition occur early enough?

Use Step 33’s temperature history (`33-reheating/history.csv` in the archive) for a decay scale of 10⁶ GeV and assume prompt tracking of the minima. The bath first heats up and then cools. The fraction of the parent population that decays between u and u + du is exp(−u) du, where u is elapsed time in parent lifetimes. The fraction of the cold source retained on a coherent branch is

    A(T_c) = ∫ exp(−u) √max[0, 1 − (T(u)/T_c)²] du,    0 ≤ u < ∞.

Using the magnitude at each instant gives the largest possible net bias for this thermal history and these couplings. The integral weights decays, not the amount of time spent cold. The required magnitude from Step 33 is 3.484 × 10⁻⁴. At M₂ = 10 M₁ and h = k = 0.40/√2, the maximum cold magnitude is 4.775 × 10⁻⁴.

| Critical temperature | Cold source retained | Maximum fraction of required bias |
|---|---:|---:|
| 500,000 GeV | 6.21% | 8.50% |
| 1 million GeV | 54.8% | 75.1% |
| About 1.316 million GeV | 73.0% | 100% |
| 2 million GeV | 88.6% | 121.4% |

This is an illustrative threshold for the **temperature at which symmetry breaks**. Step 34 varied the **decay rate scale** in another model. The two numbers answer different questions. Exceeding 100% would overproduce the asymmetry in a single branch with no other effects. Tuning T_c to reproduce the target is a fit.

### 4 · A quantitative test of sign selection

Let p be the share of the total absolute source weight that belongs to the matter-favoring branch. This is a weighted share of decays, not necessarily a geometric volume fraction. Assume equal subsequent efficiencies and compare globally integrated charges. Then

    Signed baryon yield / target = (2p − 1) × 2 C h k A / |ε_required|.

At p = 1/2 the global source cancels even when the local effects are large. At T_c = 2 million GeV, reproducing the target with these couplings needs p ≈ 0.912. Localized opposite domains are not erased by simple arithmetic. Whether they mix, whether domain walls persist and which region is observable require a spatial model.

An exactly CP-symmetric ensemble with CP-symmetric evolution assigns equal probability to each history and its conjugate. Their signed asymmetries sum to zero. A particular region can still have a nonzero sign. Explaining the sign across our observable region requires a dynamical account of domain formation and survival. In the benchmark the hot bath exceeds T_c, so a branch selected before reheating cannot simply be assumed to survive restoration.

### 5 · Checks and scope

Run from this directory with Python, NumPy, SciPy and Matplotlib.

```sh
python vacuum.py
python verify.py
```

The main calculation (`vacuum.py` in the archive) integrates a shape-preserving interpolation in log time over 241 trial temperatures. The Step 33 table covers u = 10⁻¹¹ to 50. Omitted decay weight is less than 1.1 × 10⁻¹¹. A displayed zero at the smallest temperature is a numerical truncation. The second calculation (`verify.py` in the archive) solves the energy and source equations directly in log scale factor, neglecting negligible spatial curvature during reheating. The threshold estimates differ by less than 1 GeV. That agreement tests numerical consistency only. See results (`results.txt` in the archive), checks (`checks.txt` in the archive) and the scan (`thermal-scan.csv` in the archive).

The scenario treats S as a spectator, neglects changes to expansion, branch dynamics, additional decay channels, washout and backreaction, and uses leading hierarchical decay rates. The field-dependent coupling is an effective interaction. A microscopic completion would need to control higher operators and the range of validity of this approximation. The dark particle and a shared cosmological origin remain unconfirmed.

For published context see [spontaneous CP violation and leptogenesis](https://arxiv.org/abs/1304.0921) and [two-sector leptogenesis](https://arxiv.org/abs/1101.4936). The potential, thermal tracking prescription and numerical examples here are our illustrative choices.

