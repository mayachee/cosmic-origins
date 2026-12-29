# Cosmic Origins 49 · Can an unbiased fluctuation explain our matter excess?

**Conclusion.** A region can choose one sign. The model gives equal chances for either sign and relies on particle interactions to set the size of the excess. The original fitted example fails a conditional neutrino consistency check. Changing the reheating history and couplings allows several fits. None independently predicts the measured amount.

![The sign and abundance tests](matter-test.png)

## 1. The sign test

Step 48 placed a canonical test field on a prescribed closed bouncing background. The initial state was Gaussian, and its growing amplitude was sampled at 2,109 points per region. A positive amplitude is called matter-favoring under the assumed subsequent decay law. No simulated site is a particle count.

With an even potential and no imposed force, changing both the field and its velocity to their negatives maps solutions into solutions on the same background. A symmetric initial distribution gives the two histories equal weight. The source is odd in the angular field, so the expected signed yield is exactly zero. The typical absolute yield can be nonzero.

The supplied Step 48 base.csv contains 8,192 sets of extrema and other statistics. Of these, 2,981 are everywhere positive on the grid, 2,936 everywhere negative and 2,275 mixed. The difference is only 45/√5917 = 0.585 sampling standard deviations under the fair-sign hypothesis. Pairing every grid with its mirror gives 5,917 of each uniform sign and 4,550 mixed. These mirrors are dependent copies. Uniformity at unsampled points and survival of domains through reheating remain open. This classical sampling of quantum mode statistics does not derive a measurement process or a unique initial quantum state.

## 2. Checking the amount independently

The reference cosmology gives a target net baryon number per entropy of 8.69818 × 10⁻¹¹. Step 33 uses a proton-mass approximation and the Planck physical baryon density 0.0224. For a reheating parameter of 10⁶ GeV it supplies 7.04399 × 10⁻⁷ parents per entropy, assuming the energy reservoir becomes nonrelativistic parents of mass 10¹² GeV. With a conversion factor c = 28/79 and no washout the required lepton excess per decay has magnitude 3.48401 × 10⁻⁴. Step 43 fitted the mixing X and field scale F to the width and source. The agreement with the target was built in.

Here we apply a **conditional** consistency test. Keep Step 43's leading hierarchical two-sector decay normalization with equal visible and dark couplings. Interpret the visible channel as one normalized active lepton direction coupled to the Higgs. Adopt a tree-level seesaw with v = 174 GeV, no additional cancelling contribution and negligible running. A complete Standard Model embedding could change multiplicities and coefficients. The one-direction model alone has rank one and cannot fit the two independent neutrino mass splittings.

Let h_j be the common coupling of heavy mass eigenstate j and m_j its positive mass. For the symmetric matrix below, h_j is the fourth component of the corresponding Takagi vector.

$$
\mathcal M=\begin{pmatrix}
M&0&Xe^{i\theta}&0\\
0&M_2&Y&0\\
Xe^{i\theta}&Y&0&D\\
0&0&D&0
\end{pmatrix}.
$$

Inverting the matrix gives the same coefficient that enters the decay interference,

$$
C=\sum_j\frac{h_j^2}{m_j}=(\mathcal M^{-1})_{44}
=\frac{X^2e^{2i\theta}/M+Y^2/M_2}{D^2}.
$$

The light mass contribution is μ = v²|C|. In the Step 43 approximation,

$$
\epsilon_L=\frac{3m_1}{32\pi}\operatorname{Im}
\left[\frac{(h_1^*)^2}{|h_1|^2}C\right].
$$

The phase factor has magnitude one and the imaginary part never exceeds the modulus in magnitude. Therefore with survival fraction η between zero and one and no other source or transfer,

$$
|Y_B|\leq\frac{28}{79}\,Y_N\eta\frac{3m_1}{32\pi v^2}\,\mu .
$$

This bound follows from the specific source law. It is independent of the chosen angle, duration of contraction, and sign of the fluctuations. At fixed energy per entropy, Y_N scales as 1/m₁, so increasing the parent mass alone cancels out of this ceiling as long as the same hierarchical approximation and background apply.

### Numerical test

At the original yield, the minimum μ required even with a perfect phase and survival is **0.35347 eV**. The original Step 43 parameters give **0.47630 eV**. As a deliberately generous screen, assign the entire Planck 2018 plus BAO 95% upper limit of 0.12 eV on the sum of active neutrino masses to this one direction. This cosmological bound is model dependent. Applying it presumes a compatible late universe and standard neutrino history. It is not a direct mass measurement in a bouncing universe.

| Assumed μ | Maximum baryon yield at original scale | Share of target | Minimum reheating parameter at η = 1 |
|---|---:|---:|---:|
| 0.120 eV | 2.953 × 10⁻¹¹ | 33.95% | 2.946 × 10⁶ GeV |
| 0.05013 eV | 1.234 × 10⁻¹¹ | 14.18% | 7.052 × 10⁶ GeV |

The second value is the square root of a NuFIT 6.0 atmospheric mass-squared splitting of 2.513 × 10⁻³ eV². It illustrates a normal hierarchy with a lightest mass near zero. The reheating parameter labels the decay rate in Step 33 and differs from the peak plasma temperature. The thresholds are necessary under the stated approximations. These tests do not exclude all models of two-sector leptogenesis.

## 3. Can changing the parameters restore the fit?

Yes. Fix μ to 0.05013 eV, choose an angle, and solve simultaneously for the coupling g, mixing X and reheating parameter. Reconstruct F from the one-loop minimum as in Step 43. In each row g ≈ 0.12995 and the fitted baryon yield equals the target. Each angle also admits the opposite sign. The three rows demonstrate non-uniqueness.

| Chosen angle | X in GeV | Reheating parameter in GeV | F in GeV | Time to stay within 1% in e-folds |
|---|---:|---:|---:|---:|
| 15° | 8.43 × 10⁶ | 1.415 × 10⁷ | 1.864 × 10¹⁷ | 29.65–34.46 |
| 24.638° | 5.56 × 10⁶ | 9.326 × 10⁶ | 1.350 × 10¹⁷ | 15.43–17.72 |
| 35° | 4.48 × 10⁶ | 7.513 × 10⁶ | 1.387 × 10¹⁷ | 10.32–11.70 |

For the last column we kept Step 48's fixed closed de Sitter background, release time and 46.06 available e-folds after release. The initial homogeneous displacement is zero. Initial dS/d(Ht) is ±0.1 or ±0.0001 GeV. These values test timing and are not drawn from a refitted quantum ensemble. With zero initial motion and no fluctuations the field stays at the unstable origin. Every tested nonzero pair settled at opposite angles.

The stable mass before release is H. After release the leading harmonic potential per F² is κ(cos θ − cos θ_v)², with κ = m² cos(π/4)/cos θ_v and m ≈ 5.602 GeV. During expansion dE/dt = −3(ȧ/a)F²(dθ/dt)² ≤ 0. Once the angle is in the 1% interval and its energy falls below the potential at both edges, it cannot leave while this potential and positive expansion persist. The code checks the criterion twice with different step sizes. Later thermal changes could invalidate it.

## 4. Final assessment

The strongest result is a way to reject the original benchmark under explicit assumptions, alongside examples showing why matching the abundance does not uniquely determine the mechanism. An independent determination of the couplings and reheating scale would turn the fit into a testable prediction.

For equal surviving visible and dark source magnitudes, equal efficiencies, one dark charge per particle and no symmetric relic, the observed density ratio would require a dark particle mass of about 1.78 GeV. This uses the measured density ratio as input. It does not identify a particle. No calculation here establishes a bounce, a common origin for the two sectors or the beginning of time.

The examples omit a realistic three-flavor spectrum, finite-temperature evolution, charge exchange, washout dynamics and a full dark relic calculation. The adjusted models have no recalculated spatial probabilities. A homogeneous timing test cannot establish their cosmological viability.

## Reproduction

Run in this directory with Python 3, NumPy, SciPy, mpmath and Matplotlib. The recorded versions were 2.3.5, 1.17.0, 1.3.0 and 3.10.8 respectively.

```bash
export OPENBLAS_NUM_THREADS=1
python test49.py > results.txt
python settle.py > settling.txt
python figure.py
```

The package includes the source extrema base.csv from Step 48 and inherited reheating.py from Step 33. The code checks the mass matrix by diagonalization, analytic inversion and direct numerical inversion, recovers the original width and source, verifies sign reversal, solves the refits and checks the homogeneous settling times. The logs should end in PASS. The chart uses the archived Step 48 samples. The full spatial generator is in the earlier Step 48 archive.

## Sources and conventions

- [Falkowski, Ruderman and Volansky, Eqs. 2.3, 2.4 and 4.12](https://arxiv.org/pdf/1101.4936). The toy source convention is retained for comparison with Steps 35 and 43.
- [Buchmüller, Di Bari and Plümacher, section 2](https://arxiv.org/pdf/hep-ph/0302092). See the seesaw relation. The bound above is derived here for the project normalization.
- [Planck 2018 results VI](https://arxiv.org/abs/1807.06209). Physical densities and the conditional mass-sum limit.
- [NuFIT 6.0, Table 1](https://arxiv.org/pdf/2410.05380). Oscillation scales, including the atmospheric splitting used for illustration.
