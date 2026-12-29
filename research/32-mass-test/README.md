# Cosmic Origins 32 · Can the model predict a 5 GeV particle?

**The Step 31 parameters imply a mass of 4.87 × 10¹⁵ GeV. The 5.03 GeV value comes from a separate assumption about surviving particle numbers.** Step 31 can be rescaled to fit that mass, but then it supplies far too few particles. Two other calculations below test a hypothetical low-energy interaction and an alternative way to produce a relic. They are separate models.

![Number budget at the fitted mass](mass-and-number.png)

Open **mass-lab.html** offline. Choose **Original radius**, then **Fit the mass**. The particle count is a second test independent of the mass match. The remaining panels explore a Higgs interaction and a separate thermal history.

## 1 · What does the cosmic density ratio tell us?

Set c = ℏ = 1. Let r_N be the ratio of the number of surviving, cold dark particles to the net baryon count. Assume this species accounts for all cold dark matter. Approximate the mass per baryon by the proton mass, ignoring nuclear binding, the neutron fraction and electrons. With a single mass for particles and antiparticles, count both in the surviving dark population.

    m_D = m_p (Ω_c h²)/(Ω_b h²) / r_N.

For the Planck 2018 base-model estimates 0.120 and 0.0224 and m_p = 0.938272 GeV, this is 5.02646 GeV / r_N. For r_N = 1 the target is about 5 GeV. If two dark particles survive per baryon, it is about 2.51 GeV. This calculation uses the abundance ratio as an input. It cannot independently predict the mass. The digits here track numerical reproducibility and exceed observational precision.

The Step 31 symmetry fixes Q_V = Q_D for two hypothetical complex fields. It does not establish that one unit of Q_V becomes one baryon, that the antiparticles disappear, or that D stays stable. This distinction matters because gravity and detectors respond to the total surviving mass, not just the charge excess.

## 2 · The mass scale hidden in Step 31

The reference equations assign the dimensionless parameters μ_D = m_D a_b = 2 and L = M a_b = 1000, with M = 2.435 × 10¹⁸ GeV the reduced Planck mass. Therefore

    m_D = 2M/L = 4.87 × 10¹⁵ GeV.

V also has a large mass, half of this value. The original comparison of a late D/V ratio near two concerned those two fields. Identifying V with a proton would be incorrect. At the target m_D = 5.02646 GeV one must set L ≈ 9.689 × 10¹⁷. This is an adjustment of a free scale.

The mode equations use mass terms μ_i²(1+s²η²), a unit-sphere harmonic n and a fixed dimensionless mixing pulse. L cancels. The same incoming vacuum prescription gives the same charge distribution for every L with those dimensionless inputs fixed. The supplied verification reruns the reference calculation at both scales. The mean net charge stays 0.61380942 per family, summed over all retained harmonics of the entire compact spatial section. The 45 original runs reach at most 2.36964 in absolute mean. The sampled maximum is not a theorem about unsampled interactions.

## 3 · A stronger consistency test, independent of the computed production rate

A finite-mode simulation might miss particles. We can bypass it with a generous energy bound. Use precisely the Step 31 closed three-sphere at the endpoint η = 10, trade all its positive material energy for cold dark particles at rest, and ignore the energy needed for the source, the visible sector and motion. Assume the same mass then and now and no further production after this endpoint. The Friedmann density and spatial volume are

    a = a_b A,    A = √(1+η²/4),    h_c = a′/a = (η/4)/(1+η²/4)
    ρ = 3 M² (1+h_c²)/a²,         Vol = 2π² a³.

With nonnegative remaining energies and negligible interaction at the endpoint, N_D m_D ≤ ρ Vol. Thus

    N_D ≤ 6π² M² a(1+h_c²)/m_D = 3π² A(1+h_c²)L².

This is an instantaneous matter-energy budget on a chosen spatial slice. It uses no claim of a globally conserved energy in an expanding spacetime. It is an upper bound on an available count given the assumed background density. For a semiclassical mean density the bound applies to the mean. Converting all the energy would alter the background, so the upper bound is deliberately more generous than a self-consistent solution.

For scale, take one present-day Hubble sphere in the nearly flat reference cosmology. The modeled sphere is the entire toy universe. One Hubble sphere is only a benchmark subset of the observed cosmos. These are different geometries. No identification of the toy scale factor with an observed expansion history is assumed.

    N_b ≈ (4π/3) H₀⁻³ × 3M² H₀² Ω_b / m_p = 4π M² Ω_b/(m_p H₀)
        ≈ 2.72 × 10⁷⁸.

Here h = 0.674, Ω_b = 0.0224/h² and H₀ ≈ 1.438 × 10⁻⁴² GeV. An independent calculation in SI units agrees within 0.03%, consistent with rounded constants.

| Test | Original radius | Radius fitted for one dark particle per baryon |
| --- | ---: | ---: |
| m_D in GeV | 4.87 × 10¹⁵ | 5.026 |
| Step 31 mean charge | 0.614 | 0.614 |
| Upper bound on total dark count at η = 10 | 1.52 × 10⁸ | 1.43 × 10³⁸ |
| Required dark count for r_N = 1 in one Hubble sphere | 2.72 × 10⁷⁸ | 2.72 × 10⁷⁸ |

Even the rescaled ceiling misses by a factor of about **1.90 × 10⁴⁰**. Fixing μ_D = 2, the count bound alone would require L ≥ 1.34 × 10³⁸ for r_N = 1, incompatible with the required L for the mass. Later particle production, changing masses, a different global geometry, or changing the dimensionless dynamics would be a different test. Mere expansion cannot multiply a conserved particle count. Step 31's curvature problem is independent of this failure.

## 4 · What would an experiment see at 5 GeV?

Step 31 specifies no interaction between D and a Standard Model target. To ask a testable question, separately assume a stable complex scalar with a Higgs interaction λ |D|² H†H, where H denotes the Higgs doublet. Use v = 246 GeV, m_h = 125 GeV and an assumed Standard Model Higgs width of 4.07 MeV. At tree level

    m_D² = m₀² + λ v²/2.
    Γ(h → D D*) = λ² v² √(1 − 4m_D²/m_h²)/(16π m_h).
    BR_inv = Γ/(Γ + Γ_SM).
    σ_SI = λ² f_N² m_N⁴ / [4π m_h⁴(m_D + m_N)²].

The final particles are distinct, giving twice the width of an identical real-scalar pair with the same trilinear vertex. The scattering expression is for a heavy mediator, equal nucleon couplings and zero momentum transfer. Use f_N = 0.308, m_N ≈ m_p and 1 GeV⁻² = 0.38937937 × 10⁻²⁷ cm². Only the first row below has m₀² = 0. Other couplings at fixed mass require an independently chosen mass term and could also require a vacuum-stability analysis.

| λ at 5.026 GeV | Invisible Higgs branching fraction | Nucleon cross section | Comparison |
| ---: | ---: | ---: | --- |
| 0.000835 | 0.164% | 1.83 × 10⁻⁴⁶ cm² | Below both selected limits |
| 0.005 | 5.57% | 6.56 × 10⁻⁴⁵ cm² | Below ATLAS, near the PandaX curve |
| 0.020 | 48.55% | 1.05 × 10⁻⁴³ cm² | Above both limits |

ATLAS reports a 95% confidence upper bound of 10.7% on invisible decays with standard production, implying λ below about 0.00713 for this mass and width convention. The PandaX-4T 259-day result, Fig. 3 left, has a 90% confidence spin-independent upper limit of order 10⁻⁴⁴ cm² around 5 GeV. This is a visual order-of-magnitude comparison. We do not digitize a precise exclusion point or combine likelihoods. The comparison assumes this particle supplies all local dark matter. Passing these two tests does not establish a cosmologically acceptable model.

**Ideal recoil estimate.** For a pure xenon-131 target use m_A = 131 × 0.931494 GeV, an isotropic contact interaction, full nuclear coherence, unit efficiency, no backgrounds and sharp cuts at 0.33 and 3 keV. The halo density is assumed to be 0.3 GeV/cm³. The Galactic velocity density is proportional to exp(−v²/v₀²) truncated at 544 km/s with v₀ = 220 km/s and a lab speed of 232 km/s. The nuclear cross section is σ_A = A²(μ_A/μ_N)² σ_SI with reduced masses μ. For each speed the recoil is uniform up to E_max = 2μ_A²(v/c)²/m_A. Integrate the flux times σ_A times the fraction of recoils inside the window. The first row gives a maximum recoil of 2.56 keV and about **13 ideal recoils per tonne-year**. This is not a count of observed or accepted PandaX events. Real isotope fractions, response functions, nuclear form factors and selection losses matter.

## 5 · Can a second mechanism determine the mass without the baryon ratio?

Try a separate low-mass freeze-in model. It drops the assumption of equal visible and dark excesses and starts with negligible dark particles in a standard radiation era. Thermal Higgs decays slowly populate the two dark charge states. They populate both equally, so this process cannot itself explain a charge imbalance. We impose m₀² = 0 to remove one free mass parameter, neglect inverse reactions, use Maxwell–Boltzmann Higgs statistics, constant g* = g*s and vacuum masses, and omit other production processes. This approximation is inspired by earlier Higgs-singlet calculations. Its value is as a cross-check, not a high-precision cosmological fit.

For x = m_h/T, Y = (n_D+n_anti-D)/s_entropy and K₁ the modified Bessel function, the decay integral is

    Y∞ = [45 Γ M / (2π⁴ g* √(π²g*/90) m_h²)] ∫_(m_h/Tmax)^∞ x³ K₁(x) dx.

The factor of two for the two daughters is included. In the limit of an infinite integration range the integral is 3π/2. Set Ω_D h² = 2.742 × 10⁸ (m_D/GeV) Y∞ = 0.120. Since λ = 2m_D²/v², the light-mass result scales as Ω_D h² ∝ m_D⁵. This determines a conditional mass using the measured dark abundance and the model assumptions, without input from the baryon density. It is not a parameter-free derivation.

For Tmax = 150 GeV and g* = 106.75 the low-mass root is **2.47 MeV**, with λ ≈ 2.02 × 10⁻¹⁰. The 378 choices spanning Tmax = 25–150 GeV and g* = 80, 90 or 106.75 give 2.27–3.48 MeV. This range tests assumptions and is not a confidence interval. At 5.026 GeV and the Higgs-only mass coupling, Γ/H(T=m_h) ≈ 3.05 × 10⁸ in a hot standard radiation era. That point is far outside the rare-decay approximation. A thermal treatment would require inverse processes and annihilation. At the MeV root this diagnostic is about 1.8 × 10⁻⁵. Thermal changes across the electroweak transition, competing sources and dark interactions are omitted.

## 6 · Reproduce and challenge

Run in this directory with Python 3, NumPy, SciPy and Matplotlib. Node.js is optional for the interactive checks.

    export OPENBLAS_NUM_THREADS=1
    python mass.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

- step31-scan.csv, production.py and charge.py are the earlier model inputs used for the scale test. The program reruns its reference parameters at both radii.
- portal.csv contains 1,020 mass and coupling settings. freeze-in.csv contains 378 low-mass roots. Checks include an independent density calculation, changing integration variables in the thermal source, and integrating the recoil spectrum in the opposite order.
- The offline page passed 102 coupling comparisons at the target mass, 378 freeze-in settings and four presets in a simulated document. The figure was visually reviewed. Live browser layout remains unverified.

**Next decisive question.** A viable shared source needs an extensive number of production events. A local source acting throughout an expanding thermal volume should be tested against the observed baryon yield and dark yield separately, including washout and the symmetric population. Fitting their ratio alone leaves the normalization problem untouched.

## Sources

- [Planck 2018 VI, abstract and Table 2](https://arxiv.org/abs/1807.06209) for the cosmological benchmark.
- [ATLAS invisible Higgs combination](https://arxiv.org/abs/2301.10731) and [PandaX-4T 259-day search, Fig. 3](https://arxiv.org/pdf/2507.11930#page=6) for the experimental comparisons.
- [Hoferichter et al.](https://arxiv.org/abs/1708.02245) for the Higgs–nucleon matrix element and [scalar singlet scattering, Eq. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC6959423/) for the elastic scattering convention.
- [McDonald, thermally generated gauge singlet scalars](https://arxiv.org/abs/hep-ph/0106249) and [Hall et al., Eq. 6.6](https://arxiv.org/pdf/0911.1120#page=22) for the alternative mass test. The numerical assumptions and truncations here are our own.
