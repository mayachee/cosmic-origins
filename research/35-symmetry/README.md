# Cosmic Origins 35 · Can symmetry predict the bias?

**An exchange symmetry in the decay interactions fixes the ratio of the two source asymmetries whenever they are nonzero. It leaves the absolute bias undetermined.** This is a counterexample to sufficiency of this symmetry alone. Stronger theories remain possible.

![Bias as a function of phase](symmetry-test.png)

## 1. A shared source

Use the simplified two-sector model of [Falkowski, Ruderman and Volansky, Eqs. 2.1–2.5](https://arxiv.org/pdf/1101.4936#page=8). Two heavy Majorana fermions N₁ and N₂ couple to a visible lepton and scalar via yᵢ and to a dark fermion and scalar via λᵢ. A population of N₁ particles decays down either channel. The same parent population can seed both excesses. A single decay need not create both. Interference with a quantum correction involving N₂ makes a difference between particle and antiparticle rates possible. Each ε is a difference of partial widths divided by the total decay width.

Use the leading expression for M₁ much smaller than M₂. Choose positive real y₁ and λ₁. Set u = y₁ |y₂|, w = λ₁ |λ₂|, p = arg y₂ and q = arg λ₂. In the sign convention of the calculation,

    K = (M₁/M₂) / [16π (y₁² + λ₁²)]
    ε_L = K [2u² sin(2p) + uw sin(p + q)]
    ε_D = K [2w² sin(2q) + uw sin(p + q)].

Impose exchange of the two decay channels, with identical kinematics and multiplicities in this toy interaction. Take y₁ = λ₁ = a and y₂ = λ₂ = g exp(iθ). This is an assumption about the decay sector. The real Standard Model distinguishes the sectors through gauge interactions. An exact exchange symmetry of a full theory would need further fields or structure.

## 2. A proof by varying one coupling

Substitution gives two identical sources,

    ε_L = ε_D = [3/(32π)] (M₁/M₂) g² sin(2θ).

The common first coupling a cancels. For any positive common rescaling g → t g within perturbation theory, the two sources still obey exchange symmetry and each is multiplied by t² at this order. Even a separate rule fixing θ = 45° would leave g and the heavy mass ratio free. Exchange alone allows θ = 0° and therefore zero asymmetry. Reversing θ preserves exchange and reverses both signs. The 45° choice is a diagnostic maximum, not a prediction. A CP invariant vacuum would give no CP-odd decay bias.

For M₂ = 10 M₁, the two positive magnitudes at 45° are 1.19 × 10⁻⁴ for g = 0.20 and 4.77 × 10⁻⁴ for g = 0.40. Higher-order corrections in the mass ratio and coupling are omitted. The plotted positive magnitudes compare with an absolute target. With zero initial baryon number, a positive lepton source produces negative B − L. The observed positive baryon sign requires choosing the opposite lepton sign in this convention. No sign preference has been derived.

## 3. Comparing to Step 33

Take the previous fixed parent yield Y_N = 7.0439864 × 10⁻⁷ per unit entropy. Assume one N₁ decay per counted parent, visible conversion c = 28/79, no other baryon source, and no washout or later dilution. The required source magnitude is

    |ε_L| = |Y_B|/(c Y_N) = 3.4840051 × 10⁻⁴.

If the Step 33 reservoir is interpreted as pressureless nonthermal N₁ particles, the toy width Γ₁ = a² M₁/(8π) at M₁ = 10¹² GeV implies a ≈ 5.97 × 10⁻⁹. Even fixing the lifetime this way does not fix g. Holding the yield fixed is an illustrative comparison, without recalculating the bath, degrees of freedom or production of N₁. The old reservoir was an effective source. This toy model changes the microscopic interpretation and the dark particle spin.

The exact condition in this leading approximation is

    g² (M₁/M₂) |sin(2θ)| = (32π/3) |ε_L| ≈ 0.01168.

At the assumed mass ratio this means g ≥ 0.342 approximately, with the minimum reached at maximal phase factor. This value is inferred from the target. For g = 0.40 the same target can be obtained near phase magnitude 23.43° or 66.57°. The measurements would constrain a combination of inputs.

## 4. What survives?

If net visible and dark charges survive with respective efficiencies η_L and η_D and there is no transfer between sectors, the late absolute dark-to-baryon number ratio is (79/28) η_D/η_L. Thus the 1.78 GeV ceiling from Step 33 scales by η_L/η_D at fixed observed mass density ratio. Efficiencies require dynamical calculations. Transfer reactions can even invalidate this two-efficiency description.

The Step 34 temperature estimate used the [minimal hierarchical Davidson–Ibarra bound](https://arxiv.org/pdf/1301.3062#page=10) and a specific parent yield. Adding a dark decay channel changes the total width and the loop terms. The old numerical threshold cannot be assumed in this model. This exercise does not calculate a new universal temperature threshold.

A physical prediction still requires an independently constrained coupling and mass spectrum, a source of CP violation with a definite sign, a realistic neutrino sector, coupled evolution of the charges and a stable dark relic. None has been established by the symmetry test.

## Reproduction

Run `python symmetry.py` with NumPy and Matplotlib. The script generates the graph and phase-scan.csv, using four coupling values at 361 phase points each. It checks the unsimplified formula against the exchange result, sign reversal, cancellation of the first common coupling and quadratic scaling. See results.txt. These are mathematical checks of a model, not independent experimental measurements.
