# Cosmic Origins · Can thermal contact predict an argon signal?

**Conditional estimate, 26 December 2026.** This numerical experiment follows two sectors as the universe cools. It asks how much photon mixing would make an initially cooler dark sector warm to a specified fraction of the ordinary sector's temperature. The answer depends on the epoch, starting temperatures, reaction rates and chosen tolerance. The baryon asymmetry does not set those conditions.

## Read the result

The reference mixing of 3.6 × 10⁻⁶ first reaches a temperature ratio of 0.90 at a visible temperature of about **11.47 GeV**. Larger visible temperatures are earlier in this calculation. At 20 GeV the ratio is 0.684. By 10 GeV it is 0.943. The control with no mixing reaches only 0.534 at 3 GeV.

| Visible temperature | Mixing for 90% | Equivalent argon cross section (cm²) | Mixing for 99% | Equivalent argon cross section (cm²) |
|---:|---:|---:|---:|---:|
| 20 GeV | 8.80 × 10⁻⁶ | 1.11 × 10⁻⁴² | 1.60 × 10⁻⁵ | 3.68 × 10⁻⁴² |
| 10 GeV | 2.92 × 10⁻⁶ | 1.22 × 10⁻⁴³ | 5.28 × 10⁻⁶ | 4.01 × 10⁻⁴³ |
| 5 GeV | 1.01 × 10⁻⁶ | 1.46 × 10⁻⁴⁴ | 1.82 × 10⁻⁶ | 4.74 × 10⁻⁴⁴ |
| 3 GeV | 4.55 × 10⁻⁷ | 2.98 × 10⁻⁴⁵ | 8.09 × 10⁻⁷ | 9.39 × 10⁻⁴⁵ |

Each entry solves for a specified temperature ratio at a specified epoch. The two criteria are illustrative. Temperature agreement alone cannot demonstrate chemical equilibrium or guarantee a particular relic abundance. The thermal model assumes efficient internal reactions. It does not specify how one sector initially became cooler.

At 2.513 GeV the updated DarkSide-20k projected sensitivity is roughly 4–6 × 10⁻⁴⁵ cm² by eye from Fig. 3 in [5]. The 3 GeV row straddles this range. The reference 1.86 × 10⁻⁴³ cm² sits well above the projected reach, but the 20 GeV row is also above the plotted DarkSide-50 exclusion curves. These are approximate, conditional comparisons to 90% confidence exclusion sensitivities. A detection forecast requires detector response, halo assumptions and a likelihood.

## How the calculation works

Take natural units. At visible temperature 40 GeV the dark temperature is 20 GeV. The visible radiation bath has a fixed effective degree count of 86.25. The dark bath contains a massive vector of mass 1 GeV with three polarizations and two species of mass 2.513 GeV each, a Dirac fermion and a complex scalar, with six combined states counting antiparticles. Assume fixed masses, zero chemical potentials and internally equilibrated Maxwell–Boltzmann statistics for the dark bath. The light vector transfers energy through decay to electron and muon pairs and their inverse reactions. The photon mixing ε multiplies the electric charge. In [1] the hypercharge mixing κ gives ε = κ cos θ_W at low energies.

In the notation below v and d mean visible and dark, N = ln a, and a prime differentiates with respect to N. The transfer model uses the energy moment in [2], with an equilibrium number density for the vector in each bath. For the normalized initial scale factor a = 1, solve

$$
\rho_v'=-4\rho_v-J/H,\qquad
\rho_d'=-3(\rho_d+p_d)+J/H,
$$

$$
J=m_V\Gamma_{e+\mu}[n_V^{eq}(T_v)-n_V^{eq}(T_d)],\qquad
H^2=8\pi (\rho_v+\rho_d)/(3M_{Pl}^2).
$$

For species mass m and multiplicity g use z = m/T and the modified Bessel functions K. The formulas below also specify the analytic heat capacity used to evolve temperatures.

$$
n=CTK_2(z),\quad \rho=CT^2[3K_2(z)+zK_1(z)],\quad p=nT,\quad C=gm^2/(2\pi^2),
$$

$$
d\rho/d\ln T=CT^2[(12+z^2)K_2(z)+3zK_1(z)].
$$

The visible energy density is π² g* T⁴/30. For the width see [3], Eq. 2.4.2. The visible decay width is proportional to ε² in the approximation used here. Multiplying the width by a constant f therefore divides any mixing threshold by √f and the corresponding cross section by f. A doubled rate shifts the reference 90% crossing to 14.32 GeV. Quadrupling it gives 17.76 GeV. These are sensitivity tests, not physical determinations of the hadronic width.

## What the detector comparison assumes

The code deliberately keeps the previous conversation's normalization fixed.

$$
\sigma_{\rm Ar,eq}=1.86\times10^{-43}\ {\rm cm}^2
  \left(\frac{\epsilon}{3.6\times10^{-6}}\right)^2.
$$

This quantity is an equivalent cross section per nucleon for argon. In the heavy-vector, proton-only limit the tree-level expression is 4α g_D² ε² μ_p² (18/40)² / m_V⁴, with μ_p the reduced mass, in GeV⁻². The assumed normalization corresponds to g_D ≈ 0.116 in that convention. Choosing 0.05 instead gives 3.48 × 10⁻⁴⁴ cm² at the reference mixing. This independent dark coupling affects detectability even if the temperatures are known. Neither normalization follows from solving the heat equations.

## Limitations and next physical test

- The two-sector background is radiation dominated with no ongoing reheating. The heavier parent, its decay time, entropy injection, washout and asymmetric abundances are outside this run. The GeV temperatures here are test points, not a claim that the published 0.4 GeV reheating example [1] reaches them during its radiation era.
- The reaction term omits hadrons, thermal masses, plasma mixing, scattering, quantum statistics and changes in the visible equation of state. In-medium effects at high temperature can substantially change the result [4]. The values are not observational bounds. The dark temperature can slightly exceed the visible one as massive dark species disappear.
- A quantitative next step is to use thermal rates and solve for the actual abundance of Y, Φ and the vector with the late parent source included. A criterion on the residual symmetric abundance would replace the arbitrary temperature tolerances.

## Reproduction and checks

Run `python thermal.py` with Python 3, NumPy and SciPy. The script writes both CSVs beside itself. Tested with SciPy 1.17.0. The temperatures table records the dimensionless residual of the integrated energy equation, using d(a⁴ρ_total)/dN = a⁴(ρ_d − 3p_d). Its maximum absolute value was below 3 × 10⁻⁹. The thresholds table includes three initial temperature ratios and independent Radau and BDF integrations. Maximum relative disagreement in the retrieved mixing values was below 2 × 10⁻⁷. These check numerical consistency only. The file checks.txt captures the standard output.

## Reading

1. [Davoudiasl et al., Hylogenesis, Eqs. 3–12](https://arxiv.org/abs/1008.2399) — thermal contact, asymmetric relics and proton scattering.
2. [Light from darkness, Eqs. 2.3–2.5 and Appendix A](https://arxiv.org/abs/2405.10792) — energy and number moments. Here the independent number equation is replaced by the internal equilibrium assumption.
3. [The SHiP physics case, Eqs. 2.4.2–2.4.4](https://arxiv.org/abs/1504.04855) — visible widths.
4. [Dark photons in the early universe, JHEP 08 (2026) 021](https://doi.org/10.1007/JHEP08(2026)021) — thermal production effects.
5. [Improved liquid argon ionization model, Fig. 3](https://arxiv.org/abs/2601.00597) — DarkSide-50 results and DarkSide-20k projections.
