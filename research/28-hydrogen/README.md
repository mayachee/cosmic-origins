# Cosmic Origins 28 · Can ordinary matter form a record by itself?

**Neutral hydrogen can carry a temporary statistical trace of directional radio light.** The atomic levels already exist, and an uneven radiation field drives transitions between them. The stationary example needs neither a laboratory switch nor a blank memory at a chosen starting time. It assumes a source of anisotropic radiation and a direction of influence. It does not explain the origin of those conditions.

![Two distinct experiments with hydrogen spin alignment](hydrogen-memory.png)

Open **hydrogen-lab.html** offline. Compare the two curves, choose **Uniform light**, then **Reverse time**. The first control eliminates the directional signal. The second exchanges the roles of earlier and later light by reversing stationary histories.

## 1 · What a record means here

Consider many neutral hydrogen atoms in a small cloud, illuminated near the 21 cm transition. Which of two perpendicular directions was brighter? A record exists if the probability distribution of the atoms' internal states now depends on the earlier answer. A single atom gives almost no information. We compute an ensemble effect.

Known atomic alignment physics motivates the model. In Step 26 the signal was a relative quantum phase between two three-mode components. Here it is the orientation of a radiation intensity pattern. An intensity measurement alone cannot distinguish those Step 26 signs. Step 27 computed one local tidal response. We have not derived this radiation pattern from that tide. This is a separate test of how natural matter can record information.

## 2 · Four hydrogen states and two light patterns

Use the singlet ground level g and three degenerate F = 1 hyperfine states in a Cartesian magnetic-dipole basis x, y, z. These are linear combinations of magnetic quantum number states. The population difference below is a rank-two alignment, not a net magnetic moment. Neglect magnetic fields and coherent driving. The incident radiation is incoherent, unpolarized and has principal axes fixed in space. For unit propagation direction u take the line occupation per polarization to be

    n(u,t) = n [1 + ε s(t) (u_x² − u_y²)],    s ∈ {+1,−1}.

An equal mixture of the signs has no preferred x or y axis on average. Use ε = 10⁻⁵ as a chosen test amplitude. It is not a measured local 21 cm quadrupole.

Transversality gives intensity weight 1−u_i² for dipole i. Normalize to its angular mean 2/3. Using ⟨u_x⁴⟩ = 1/5 and ⟨u_x²u_y²⟩ = 1/15, the three weighted occupations are

    n_x = n(1−s ε/5),    n_y = n(1+s ε/5),    n_z = n.

For example, the coefficient for x is (−1/5+1/15)/(2/3) = −1/5. The signs of the rates reflect the transverse geometry. We assume a bath broad enough to treat the line with a single occupation and ignore changes in the bath caused by this dilute cloud.

Let A be the Einstein spontaneous transition rate for each upper state. The population equations for i = x,y,z are

    dp_i/dt = A n_i p_g − A(1+n_i) p_i + γ [(p_x+p_y+p_z)/3 − p_i]
    p_g = 1 − p_x − p_y − p_z.

The first term is absorption. The second includes spontaneous and stimulated emission. The last term is optional isotropic redistribution within the triplet. It is illustrative, not a model of the full hydrogen collision network. The density matrix stays diagonal for this symmetry and an initially diagonal state. At ε = 0 and in equilibrium,

    p_g = (1+n)/(1+4n),    p_i = n/(1+4n).

Swapping s exchanges x and y. Total triplet occupancy cannot distinguish two sign-reversed histories with matched initial populations. Directional readout is essential. For an illustrative optical readout, spontaneous emission along z from the two transverse dipoles populates orthogonal linear polarizations. Its polarized component is proportional to p_y−p_x up to the chosen polarization convention. Detecting it requires treating line transfer, including stimulated and absorbed radiation.

## 3 · How quickly does an existing record fade?

Define D = p_y−p_x. Subtract the two rate equations and retain linear order in ε around the isotropic equilibrium. The source is 2 A n ε s (p_g−p_i)/5. Thus

    τ = 1 / [A(1+n)+γ]
    D₀ = 2 A n ε τ / [5(1+4n)]
    dD/dt = (D₀ s − D)/τ.

For a sustained pattern the equilibrium value is ±D₀ at this order. When illumination becomes isotropic the decay D(t) = D(0) exp(−t/τ) is exact in this rate model at constant n. The half-life is τ ln 2. This is decay of an ensemble imbalance, not a promise that individual atoms never change state.

For the reference case take redshift z = 50, Tγ = 2.725(1+z) kelvin, T* = 0.068 kelvin, n = 1/[exp(T*/Tγ)−1], A = 2.85 × 10⁻¹⁵ per second and γ = 0. Use 31,557,600 seconds per year. Then n ≈ 2,043, τ ≈ 5,439 years and the half-life is about **3,770 years**. Background photons accelerate relaxation enormously compared with spontaneous emission alone. Setting γ = A(1+n) halves both the half-life and the sustained imbalance. The actual rate in a cloud depends on its environment.

## 4 · Can a record form without an assigned blank state?

Use a stationary source switching at rate 1/(2T) in either direction. Its correlation is ⟨s(t)s(t+h)⟩ = exp(−|h|/T). This follows by solving the two-state rate equation for the expected sign. T = 10,000 years is an illustrative input, independent of the hydrogen rates. The source alone is statistically time symmetric. Take the joint stationary ensemble so there is no initial switch at a particular time. The bounded solution of the linear response equation is

    D(t) = D₀ ∫₀^∞ exp(−u/τ) s(t−u) du/τ.

Let d be the value +1 for atomic state y, −1 for x and zero for g or z. For h ≥ 0 define C_p(h) = ⟨d(t)s(t−h)⟩ and C_f(h) = ⟨d(t)s(t+h)⟩. By symmetry these are the respective conditional means of d given sign +1. They are signed cross moments, not Pearson coefficients or probabilities of guessing correctly.

Inserting the source correlation in the integral and splitting at u = h gives, for q = τ/T,

    C_f / D₀ = exp(−h/T)/(1+q)
    C_p / D₀ = exp(−h/τ)/(1+q) + [exp(−h/T)−exp(−h/τ)]/(1−q).

At q = 1 the last term becomes (h/τ) exp(−h/τ). Because |h−u| < h+u for h,u > 0, the earlier-light integral is strictly larger for finite positive T, τ and D₀. The peak occurs at h = τ ln[(1+q)/2]/(q−1), with limit τ/2 at q = 1. The peak is about 3,087 years in the reference case.

| Separation in years | Earlier light, per billion | Later light, per billion |
| ---: | ---: | ---: |
| 0 | 0.317 | 0.317 |
| 3,087 | 0.359 | 0.233 |
| 5,000 | 0.349 | 0.192 |
| 10,000 | 0.274 | 0.117 |

Later light is partly predictable because the source tends to retain its sign. The absolute signals both vanish at large separation even when their ratio is large.

## 5 · Where the direction of time entered

The radiation source drives the atoms independently of their state. This is a driven open system with a forward relaxation law. It has no detailed balance in the joint process for nonzero ε. One check is the cycle (g,+) → (y,+) → (y,−) → (g,−) → (g,+). Write n₊ and n₋ for the two y occupations. The product of the forward rates divided by that of the reverse rates is n₊(1+n₋)/[n₋(1+n₊)] ≠ 1. This violation remains even though the marginal light process has symmetric switching.

The code verifies this with the eight-state stationary generator Q in the column convention and stationary probabilities π. Its reversed generator is diag(π) Qᵀ diag(π)⁻¹. The reversed dynamics swaps C_p and C_f. In general it changes the source switching rates conditional on the atom. This is a comparison of path probabilities, not an instruction for physically reversing an atom. The arrow follows from how the source and gas are coupled. Ordinary time already appears in the equations.

## 6 · How difficult would the record be to read?

A fixed small imbalance b gives a variance per atom of approximately 2n/(1+4n)−b². Under ideal independent sampling the signal-to-noise ratio is |b|√(N/variance). Taking b = 3.491 × 10⁻¹⁰ as an example gives about 4.1 × 10¹⁸ atoms for a ratio of one, or 1.0 × 10²⁰ for five. This benchmarks counting noise at a fixed imbalance. Under a shared random illumination history, increasing the number of atoms cannot remove the uncertainty about that history. This is not an instrument forecast or evidence of a detection.

## 7 · Checks, limitations and next measurement

Run with Python 3, NumPy, mpmath, Matplotlib and optionally Node.js.

    python hydrogen.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- verify.py solves the stationary eight-state chain at 46 decimal digits and exponentiates the generator without linearizing in ε. The maximum absolute deviation from the first-order prediction divided by D₀ was below 2.2 × 10⁻¹² across 20 comparisons. It also checks the reversed generator, equilibrium control, angular weights and peak formula.
- alignment.csv contains 5,808 parameter settings. check.js compares the offline lab with them and tests the buttons through a simulated document. The static figure was checked visually. A live browser executable was unavailable for layout testing.
- This assumes fixed redshift during the short experiment, a prescribed unpolarized radiation spectrum and no gas transport, magnetic precession, Lyman-alpha pumping or detailed collision physics. It produces no permanent archive. The next physical test would compute the outgoing polarized radiation from a cloud, then determine how much of the trace survives transport to another cloud or observer.

### Background reading

- [Venumadhav et al., New probe of magnetic fields in the prereionization epoch I](https://arxiv.org/abs/1410.2250) for the atomic alignment mechanism, radiation and competing processes.
- [Standard Model Prediction for Cosmological 21cm Circular Polarization](https://arxiv.org/abs/2005.10250) for the cosmological spin quadrupole. The circular polarization mechanism in that paper requires additional physics beyond this population model.
- [21 cm transition rates and line physics](https://doi.org/10.1103/PhysRevD.108.063503) and [background temperature scaling](https://arxiv.org/abs/astro-ph/0208027) for the numerical inputs.

The switching illumination, its amplitude and its timescale are test choices. The calculated memory times and correlation ratios are conditional results from this simplified model.
