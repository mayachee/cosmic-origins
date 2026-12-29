# Cosmic Origins · Can the matter excess predict a detector signal?

**26 December 2026 · Numerical model test.** Five combinations of dark photon mixing and decay bias reproduce the same two abundance targets while their scattering cross sections span a factor of 100. The abundances alone cannot identify the mixing in this model. The exercise makes no claim that the hypothetical particles exist or that all five points pass other experimental constraints.

![Comparison of yield and argon cross section](comparison.png)

## How to read the two experiments

1. **Hold the bias fixed.** Set the net baryon number per parent decay to 8.96344 × 10⁻⁵ using the visible yield at the largest mixing. Hold the bias, parent abundance, masses, decay time and dark coupling fixed. Increasing the mixing tenfold lowers the baryon yield 0.124% and raises the scattering estimate 100-fold. See mixing.csv.
2. **Allow the unknown bias to vary.** Fit one bias per mixing to the target yield. The required biases range from 8.95231 to 8.96344 in units of 10⁻⁵. All five runs give the same abundance ratio to the displayed precision. See matched.csv. This explicitly tests whether the abundance pair identifies the mixing.

| Photon mixing | Fixed-bias yield in units of 10⁻¹¹ | Bias for yield 8.70 × 10⁻¹¹, in units of 10⁻⁵ | Argon equivalent, cm² per nucleon |
|---:|---:|---:|---:|
| 3.6 × 10⁻⁷ | 8.711 | 8.95231 | 1.86 × 10⁻⁴⁵ |
| 6.0 × 10⁻⁷ | 8.706 | 8.95709 | 5.17 × 10⁻⁴⁵ |
| 1.2 × 10⁻⁶ | 8.702 | 8.96103 | 2.07 × 10⁻⁴⁴ |
| 2.4 × 10⁻⁶ | 8.701 | 8.96290 | 8.27 × 10⁻⁴⁴ |
| 3.6 × 10⁻⁶ | 8.700 | 8.96344 | 1.86 × 10⁻⁴³ |

## Why the answer is ambiguous

Let X denote the total population of a nonrelativistic parent and its antiparticle. Let b be the mean excess of visible baryons created per decay, independent of photon mixing ε. With no washout, the surviving comoving excess is b times the number of parents that have decayed. Annihilation removes one particle and one antiparticle together. A hundred such events remove 200 particles but leave their number difference unchanged.

After all parents decay, the baryon yield is b times the starting parent yield divided by the growth of visible comoving entropy. The calculated entropy growth factor ranges from 1.0290 to 1.0303 in the main scan. Heat exchange changes this dilution slightly. A small adjustment of b compensates for that change.

Each surviving dark species carries −1/2 baryon number. In the absence of residual pairs, one Y and one Φ per net baryon give a density ratio 2 × 2.513 / 0.93827 = 5.35667. This is built into the masses, which were selected using the rounded ratio 0.120 / 0.0224 from the Planck fit. The simulation tests whether unwanted pairs spoil it.

## Which coupling matters for surviving pairs?

In this approximation, the annihilation rate scales as the fourth power of the dark gauge coupling gD. The equivalent argon cross section scales as gD² ε². The photon mixing determines the coupling to ordinary electric charge. The dark coupling also controls the efficiency of annihilation into two dark photons. These parameters can vary independently.

At the largest mixing, reducing gD from 0.1156 to 0.05 leaves about 11% of the final mass in symmetric pairs. A scan puts the 1% crossing near gD = 0.059 at both ends of the mixing range. This is a diagnostic for one assumed rate and a chosen tolerance, not a measured limit. The rate is approximate for the scalar and the precise results depend on the thermal history. See annihilation.csv.

## Model and numerical method

Use natural units, a flat expanding background, e-fold time N = ln a and initial scale factor 1. The visible and dark temperatures start at 40 and 20 GeV. The initial parent yield is 10⁻⁶ per unit of initial visible entropy. The 2 TeV parents are an assumed nonthermal reservoir. Their decay rate is the visible-only Hubble rate at 1 GeV. This is an effective source model. It does not derive the parents from reheating or compute a particle-physics CP phase. The two channels have mean dark branching fraction B = 0.5 and net bias b. The total energy delivered to the dark bath per decay averages B times the parent mass.

Write Dn = dn/dN + 3n, S = Γ_X n_X/H and Δ for the visible excess and each dark number excess. Then

    Dn_X = −S
    DΔ = b S
    Dn_i,minus = (B−b) S/2 − <σv>/H [ n_i,minus (n_i,minus + Δ) − n_i,eq² ]

The majority density is the minority density plus Δ. Charge conservation here follows by construction. The two dark species have equal mass m. For both species the s-wave annihilation rate is approximated by gD⁴ sqrt(1 − mV²/m²) / (16πm²), with mV = 1 GeV. The baryon-normalized mass ratio includes the residual particle-antiparticle pairs.

The two energy equations use a prime for d/dN.

    ρv' + 3(ρv + pv) = (1−B) mX S − J/H
    ρd' + 3(ρd + pd) = B mX S + J/H
    J = mV ΓV [nV,eq(Tv) − nV,eq(Td)]
    H² = 8π (ρv + ρd + mX nX) / (3 MPl²)

The mediator is internally equilibrated. Its width includes only the electron and muon channels. The dark bath uses Maxwell–Boltzmann energy and number moments. At high temperatures impose chemical equilibrium for pairs at fixed Δ, so their total density per species is sqrt(Δ² + 4 n_eq²). At visible temperature 170 MeV initialize the separate minority equations continuously from these totals. The temperature equations include the changing pair abundances in the dark energy density. In contrast to the preceding constant-degree calculation the visible pressure here uses a smooth toy function g_p(T) defined in model.py, with entropy dp/dT and energy T dp/dT − p. This is an illustrative crossover, not a precision plasma calculation.

Numerical integration stops at visible temperature 20 MeV. The CSV columns ending in ‘at_end’ are values there. For the remaining s-wave annihilations, neglect inverse reactions, hold the radiation degree count fixed and assume radiation domination. For each species the minority-to-majority ratio then acquires a factor exp(−<σv> Δ_end/H_end). The columns ratio and symmetric_fraction include this extrapolation. No physical significance is assigned to tiny minority fractions below solver precision. The zero-bias control has vanishing yield to numerical precision, so its matter ratio is undefined.

The elastic scattering estimate uses a heavy mediator relative to the momentum transfer, proton-only coupling, an argon-40 target and both dark species making up the local halo. In natural units it is 4 α gD² ε² μ_p² (18/40)² / mV⁴, multiplied by 0.389379 × 10⁻²⁷ for cm². The chosen gD reproduces the prior normalization and has no independent experimental determination here. An actual event count would also require halo velocities, exposure and detector response.

## Checks and limits

- Two stiff solvers, Radau and BDF, agree on the yield within 6 × 10⁻⁸ relative and on the mass ratio within 3 × 10⁻⁸ relative at the four validation points. Changing the switch temperature to 185 MeV or the integration endpoint to 25 MeV moves the ratio by less than 0.002%. See validation.csv.
- The code checks comoving charge against the integrated parent loss and tests the integrated total energy equation. The validation is numerical. The assumptions about particles and the early universe remain unverified.
- The variations.csv runs test the initial temperature ratio, decay timing, transfer width, parent yield and zero bias. Halving the initial parent yield approximately halves the net baryon yield.
- This model omits washout, hadronic widths, in-medium mixing, full momentum distributions and a microscopic derivation of the decay asymmetry. Successful thermalization inside the dark sector is assumed. Do not interpret the cases as a confidence interval or a complete fit. Independent measurements of the coupling or a microscopic relation between b and ε could break the degeneracy.

## Reproduce

Use Python 3.10+ with SciPy, NumPy and Matplotlib. Run from this folder in order.

    python run_study.py
    python equal_yields.py
    python figure.py

The first command prints diagnostics and recreates four CSVs. The second makes matched.csv. The last rebuilds the graphic. The numerical core requires only SciPy and its dependencies. checks.txt captures the study output.

## Research references

- [Davoudiasl et al., Hylogenesis](https://arxiv.org/abs/1008.2399), Eqs. 3–12. Decay asymmetry, symmetric annihilation and scattering.
- [Iminniyaz, Drees and Chen](https://arxiv.org/abs/1104.5548), Eqs. 6–10. Particle and antiparticle Boltzmann equations.
- [Light from darkness](https://arxiv.org/abs/2405.10792), Appendix D. Energy transfer by decay and inverse decay.
- [SHiP physics case](https://arxiv.org/abs/1504.04855), Eq. 2.4.2. Leptonic widths.
- [Planck 2018 cosmological parameters](https://arxiv.org/abs/1807.06209). Reference densities in flat ΛCDM.
- [Elor, Escudero and Nelson](https://arxiv.org/abs/1810.00880). Baryon-to-entropy reference value, rounded here to 8.7 × 10⁻¹¹.
- [Updated argon response study](https://arxiv.org/abs/2601.00597), Fig. 3. DarkSide-50 limits and DarkSide-20k projections.
