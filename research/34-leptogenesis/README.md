# Step 34 · Can minimal leptogenesis supply the required bias?

Identify the effective pressureless parent of Step 33 with a nonthermal population of the lightest heavy Majorana neutrino. This test changes the particle interpretation while holding the Step 33 reheating history fixed. Assume hierarchical masses, three heavy neutrinos, a single total asymmetry dominated by the lightest state and no differential flavour effects, resonant enhancement or erasure. For a best case, use the [Davidson–Ibarra bound, Eq. 1.34](https://arxiv.org/pdf/1301.3062#page=10) in the nonsupersymmetric type-I seesaw.

    |ε₁| ≤ 3 M₁ (m_heaviest − m_lightest) / (16π v²)

For M₁ = 10¹² GeV, v = 174 GeV and an illustrative light-neutrino mass difference of 0.05 eV, the ceiling is 9.86 × 10⁻⁵. Step 33 needed 3.48 × 10⁻⁴ per decay at a decay scale of 10⁶ GeV. The maximum is about 28.3% of the target. The bound alone cannot establish that any particular model attains it.

Multiplying by the [Step 33](../33-reheating/) parent yield and 28/79, the upper limit on the net baryon yield first reaches the target near 3.53 × 10⁶ GeV as the decay scale varies. This scale labels the decay rate. It differs from the peak plasma temperature. Changing the lifetime changes the underlying couplings, so this is only an optimistic necessary condition in this test. It does not establish a viable neutrino spectrum or a common dark source.

Run `python bound.py` with NumPy and SciPy. The [next calculation](../35-symmetry/) adds a dark decay channel and changes the loop amplitudes and width. This temperature threshold does not automatically carry over.
