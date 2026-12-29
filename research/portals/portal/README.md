# Cosmic Origins · A quantum origin for photon mixing?

**26 December 2026.** We tested whether a quantum correction could set the rate for scattering off argon. The mechanism explains why a rate might be small. It gives a unique number only after we specify the heavy mass ratio, couplings and any independent mixing contribution.

Open **portal-mixing.html** locally to change the mass gap. Run **python portal.py** with SciPy installed to regenerate predictions.csv, checks.csv and inverse.csv. The previous model and a description of its assumptions are included. All energies are in GeV. This is a hypothetical model, with no new experimental data.

## The two new particles

Choose two colorless, weak-singlet Dirac fermions with the same unit electric charge and opposite unit dark charges. They are hypothetical heavy particles distinct from the parent X and the dark relics Y and Φ. For example, electric charge −1 for both and dark charges +1 and −1 give opposite signs for the loops. The sign convention for the dark gauge field can be reversed.

Rizzo's [Eqs. 1–2](https://arxiv.org/pdf/2511.13632#page=2) give the small-momentum, one-loop threshold contribution. The products of the charges sum to zero, so the arbitrary logarithmic reference scale drops out.

    ε_loop = e gD / (6π²) × ln(M2/M1)
    ε_total = ε_other + ε_loop

This study sets ε_other to zero and treats both couplings as constant. A direct kinetic mixing term is generally allowed by the gauge symmetries. Cancellation of the common logarithm alone does not eliminate such a term. For an example of how independent mixing affects direct detection in another model, see [Hapitas et al.](https://arxiv.org/abs/2108.12440).

In a symmetric messenger sector, exchanging the two fermions and reversing the dark gauge field cancels the mixed term for equal masses. An exchange-odd neutral scalar S with opposite Yukawa couplings would give masses M ± y⟨S⟩. For small splitting, |ε_loop| is approximately e gD |y⟨S⟩|/(3π² M). This is an illustration of a possible symmetry-breaking source. We have no independent value for y⟨S⟩. A full theory would also have to implement the symmetry in the other interactions and provide acceptable decay channels for charged messengers.

## Forward test

Take M1 = 2000 and gD = 0.115585, the prior illustrative coupling. Keep the previous two 2.513 GeV relics, the 1 GeV vector, and the previously fitted decay bias fixed. Only the mixing sent to the coupled thermal calculation changes. No heavy messenger population is added to the bath that starts at 40 GeV.

| Gap (GeV) | Loop mixing | Argon equivalent cm² per nucleon | Baryon yield × 10¹¹ |
|---:|---:|---:|---:|
| 1 | 2.955 × 10⁻⁷ | 1.253 × 10⁻⁴⁵ | 8.7130 |
| 2 | 5.908 × 10⁻⁷ | 5.009 × 10⁻⁴⁵ | 8.7063 |
| 6 | 1.771 × 10⁻⁶ | 4.499 × 10⁻⁴⁴ | 8.7011 |
| 10 | 2.948 × 10⁻⁶ | 1.247 × 10⁻⁴³ | 8.7002 |
| 12 | 3.536 × 10⁻⁶ | 1.794 × 10⁻⁴³ | 8.7000 |
| 20 | 5.881 × 10⁻⁶ | 4.964 × 10⁻⁴³ | 8.6996 |

The dark-to-baryonic mass ratio stays at 5.35667 at this coupling because the chosen masses set it once symmetric pairs annihilate. The 20 GeV case appears in tension with the solid red DarkSide-50 curves at 2.513 GeV in [Fig. 3](https://arxiv.org/pdf/2601.00597#page=5). No detector likelihood was evaluated. The larger gaps here are sensitivity examples, with no presumption of experimental viability.

## What an experiment could constrain

For a vector coupled only to proton charge in the contact limit, the effective argon cross section is proportional to gD² ε_total². With only the two loops this is proportional to gD⁴ ln²(M2/M1). A measured scattering amplitude could constrain this combination. It cannot distinguish a pair near 2 TeV from one near 6 TeV with exactly the same mass ratio in this approximation.

The earlier assumed ε = 3.6 × 10⁻⁶ needs a fractional gap of 0.6109%, or 12.22 GeV at M1 = 2 TeV for the reference gD. This is an inverse fit. At gD = 0.06 the same mixing needs 23.60 GeV, while the same cross section requires 45.72 GeV. The two questions give different answers because gD enters scattering directly as well as through the loop.

The 4–6 × 10⁻⁴⁵ cm² band is a rough visual reading of the updated DarkSide-20k 90% exclusion sensitivity projections at 2.513 GeV, across two detector response assumptions. Its edges map to 1.79–2.19 GeV at the reference coupling or 6.64–8.14 GeV at gD = 0.06. This is neither a confidence interval on the mass gap nor the only range the detector could test. Larger cross sections are ordinarily easier to exclude. A discovery statement requires exposure, backgrounds, efficiency, and a likelihood.

## Validation and limitations

The numerical integral uses the standard fermion vacuum polarization with weight x(1−x) and logarithm of [M2²−q²x(1−x)]/[M1²−q²x(1−x)], prefactor e gD/(2π²). At q² = 0 its integral gives the displayed formula. Changing to q² = (1 GeV)² changes the loop by less than 6 × 10⁻⁸ fractionally for these masses. That checks momentum dependence in vacuum only. The tests cover equal masses, charge interchange, common mass rescaling, inversion, total energy and charge residuals, and six cross-checks of the thermal solver with a second method. The HTML formulas were checked against all 12 Python points.

The calculation uses the earlier simplified thermal treatment, including approximate pair annihilation, no asymmetry washout, assumed internal equilibrium and only leptonic mediator widths. It omits plasma corrections to the mixing, higher loops, competing heavy thresholds and full accelerator and detector constraints. For the production mechanism and scattering assumptions see [Hylogenesis](https://arxiv.org/abs/1008.2399). The previous study's methodology is reproduced in abundance-method.md.
