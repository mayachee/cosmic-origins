# Cosmic Origins 27 · Can a finite detector feel the long wave?

**For the scalar channel of a simple tidal detector, a long wave leaves a signal proportional to the inverse square of its wavelength.** Doubling a sufficiently long wavelength at fixed potential amplitude reduces this response by about four. A second loss of sensitivity occurs when different parts of a shorter wave cancel under the detector's weighting. Expansion can remove that cancellation.

![Finite detector response](tidal-response.png)

Open **tidal-lab.html** offline and choose **Cancellation**. Then select **Scale factor doubles**. The initial response is zero, while the time average is about 3.724 in the units below. The spheres show the initial tide along the wave direction, with separate color scales. The detector weights the center more than the edges. The drawing shows a cross section of a three-dimensional integral.

## What changed since Step 26?

The autonomous detector in Step 26 addressed whole Fourier modes. We now study the response of one finite spatial region. Consider a freely falling center and an array of ideal tidal sensors, using local physical distance and proper time. Assume a radius R far below the Hubble radius, negligible light travel time relative to the background evolution, and fixed physical weighting. We calculate the linear signal to be recorded. We do not derive the array's matter dynamics, write operation, phase reference or energy cost. The center can be freely falling while maintaining a fixed physical array requires engineering.

## 1 · Define what can be measured

Set c = 1. Use a spatially flat, matter-dominated universe, a linear growing scalar perturbation, negligible anisotropic stress, and a potential Φ constant in time in comoving coordinates. Take the electric Weyl tensor in a local orthonormal frame, with sign convention

    E_ij = (∂i∂j − δij ∇²/3) Φ

where derivatives are with respect to physical distance. Equivalently use comoving derivatives and multiply by 1/a². E measures the trace-free tidal distortion and vanishes on the unperturbed background. A constant or a pure gradient added to Φ drops out exactly. This is a direct test of local curvature. It does not prove a cancellation of every contribution to an observed primordial three-point function.

For a single wave Φ = Φ₀ X cos(q n·r) with physical wavenumber q = k/a = 2π/λ and dimensionless amplitude X, place the detector at a crest and align the measured direction with the unit wave direction n. Its central worldline has no first-order potential gradient. For a direction m at angle θ to n the projection is

    E_mm = −q² (cos²θ − 1/3) Φ.

With the aligned choice, E_nn = −(2/3)q² Φ. For an arbitrary phase at the center multiply the spherical response by the cosine of that phase. A single projection can also vanish at cos²θ = 1/3. A tensor array can measure additional projections. The assumptions here favor a detectable signal.

## 2 · Integrate over a finite ball

Use a normalized positive weight w(r) = 15(1−r²/R²)/(8πR³) for r ≤ R and zero outside. Form the dimensionless output D = −3 R² ⟨E_nn⟩_w/(2Φ₀). With y = qR, angular integration gives

    D = G(y) X
    G(y) = y² (15/2) ∫₀¹ u² (1−u²) sin(yu)/(yu) du
         = 15 j₂(y)
         = 15 [(3/y³ − 1/y) sin y − 3 cos y/y²].

Here j₂ is the spherical Bessel function. Use the regular limit at zero. Expanding the integrand gives G = y² − y⁴/14 + y⁶/504 + O(y⁸). The quadratic suppression follows from two spatial derivatives. It applies to any normalized finite spherical weight at leading order. The first peak and cancellation depend on this particular weight.

| Initial y | Wavelength / R | Instantaneous G | Time average if a doubles |
| ---: | ---: | ---: | ---: |
| 0.01 | 628.32 | 0.0001000 | 0.0000481 |
| 0.1 | 62.83 | 0.009993 | 0.004804 |
| 3.342094 | 1.8800 | 4.60188 | 3.38832 |
| 5.763459 | 1.0902 | 0 at the root | 3.72355 |
| 7 | 0.8976 | −2.01399 | 2.39989 |

These are signed response coefficients. Values above one are allowed because two derivatives and a factor R² enter the definition. A wave that cancels at the chosen radius can remain detectable at another radius.

## 3 · Include expansion and noise

Since a ∝ t^(2/3), a fixed comoving wave grows in physical wavelength. With initial y, final-to-initial scale factor ratio A and elapsed fraction u of the measurement interval, the proper-time average is

    Ḡ(y,A) = ∫₀¹ G(y / [1+(A^(3/2)−1)u]^(2/3)) du.

At A = 1 use the instantaneous value. For A > 1 the leading small-y coefficient is 3(1−A^(−1/2))/(A^(3/2)−1), about 0.480565 at A = 2. The curve describes averaging signed samples from an ideal array, with no detector backreaction or frequency response.

To isolate one channel, suppose X,Y,Z are centered unit-variance variables with third moment κ. Give the output D = Ḡ X + η independent zero-mean noise with standard deviation σ after averaging. Leave Y and Z ideal. Then

    ⟨D Y Z⟩ = Ḡ κ
    ⟨D Y Z⟩ / std(D) = κ Ḡ / √(Ḡ²+σ²).

At nonzero gain and zero noise the normalized magnitude is unchanged. A very small gain alone does not erase a normalized correlation. At fixed nonzero noise, however, long waves become difficult to measure. For the illustrative initial y = 1/128, σ = 0.01, the signed fraction is 0.610% instantaneously. The y here depends on the physical radius. It is independent of the N label used for a triangle in Step 25 unless one specifies how to match them. The noise is illustrative. This ratio is neither a detector accuracy nor a constraint from sky data.

## 4 · Reproduce the checks

Run in this directory with Python 3, NumPy, SciPy and Matplotlib. Node.js is optional for the offline lab checks.

    python tidal.py > results.txt
    python verify.py > checks.txt
    python visual.py
    node check.js > lab-checks.txt

The independent check averages the original plane wave using radial and angular quadrature, then integrates over scale factor with weight √a. Across 400 comparisons the largest absolute discrepancy with the Bessel and proper-time calculation was below 4 × 10⁻¹⁴. The interface uses 4,816 precomputed entries. A simulated document test compared all entries and checked the presets. The static graph was reviewed visually. Live browser layout was not tested.

## Scope and next experiment

The scalar response alone cannot establish the survival of Step 25's scalar–tensor–tensor signal. A complete local test would propagate all three modes through the relevant cosmic epochs, form local tensor observables, and integrate their joint correlation over directions and polarizations. It should include projection and coordinate effects, causal sampling and realistic noise. In particular, the y² here concerns a single tidal amplitude at fixed potential. It is not a derived scaling for the whole observed bispectrum.

### Background reading

- [Ip and Schmidt, Large-Scale Tides in General Relativity, especially equation 5.6](https://arxiv.org/abs/1610.01059) relates the scalar potential to the trace-free tidal tensor.
- [Dai, Pajer and Schmidt, Conformal Fermi Coordinates](https://arxiv.org/abs/1502.02011) explains how a local observer separates physical tides from coordinate effects.
- [Schmidt, Pajer and Zaldarriaga, Large-Scale Structure and Gravitational Waves III](https://arxiv.org/abs/1312.5616) studies the distinct effects of scalar and tensor tides.

The particular window, numerical examples and noise comparison are calculations for this model.
