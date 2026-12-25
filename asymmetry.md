[Contents](README.md) · Chapter 3

# Why did matter survive?

![Gold and violet currents emerging from a common region](shared.png)

Imagine a room of people, each with a matching partner, except for one extra person. If every pair leaves together, the one remaining person tells you almost nothing about how many pairs there were. Annihilation plays a similar role in the early universe. **The puzzle is where the excess came from.**

## Hylogenesis in five pictures

| Starting point | A tiny bias | Annihilation | Surviving populations | A possible test |
| --- | --- | --- | --- | --- |
| ![Balanced parents](balanced.png) | ![Biased decay](bias.png) | ![Surviving excess](annihilation.png) | ![Halo](halo.png) | ![Pion search](pion.png) |

Baryon number is a way to count matter. A quark has $+1/3$, a proton or neutron has $+1$ and an antiproton has $-1$. The proposed model lets dark particles carry a compensating amount. A negative baryon number does not imply negative mass or repulsive gravity.

Start with $N$ heavy particles and $N$ antiparticles, produced out of thermal equilibrium. Each parent has two possible decay channels. In the table, a dark final state can contain more than one particle.

| Parent | Visible channel | Dark channel | Total baryon number per decay |
| --- | --- | --- | --- |
| $X$ | Three quarks with probability $p+\epsilon$ | Positive dark state with probability $1-p-\epsilon$ | +1 |
| $\bar X$ | Three antiquarks with probability $p-\epsilon$ | Negative dark state with probability $1-p+\epsilon$ | −1 |

Each row adds to probability one, provided $0\le p\pm\epsilon\le1$. Subtracting the expected counts gives

$$
\Delta B_V=N[(p+\epsilon)-(p-\epsilon)]=2N\epsilon,
$$

$$
\Delta B_D=N[(1-p-\epsilon)-(1-p+\epsilon)]=-2N\epsilon.
$$

Total baryon number stays zero. With a billion of each parent, $p=0.5$ and $\epsilon=10^{-6}$, the expected excess is 2,000 positive units in the visible sector and 2,000 negative units in the dark sector. These are statistical expectations. Setting $\epsilon=0$ removes both expected excesses.

![Heavy particles decaying above the hypothetical surviving populations](survivors.png)

## Where could the bias come from?

Two quantum amplitudes can interfere. Let their magnitudes be $a_1,a_2$, their CP-even phase difference be $\Delta\delta$, and their CP-odd phase difference be $\Delta\phi$. Reversing the CP-odd phases and subtracting the squared amplitudes yields

$$
|A|^2-|\bar A|^2=-4a_1a_2\sin(\Delta\delta)\sin(\Delta\phi).
$$

Both phase differences matter. A nonzero difference in partial rates is possible even when total decay rates agree. [CERN has measured CP violation in baryon decays](https://home.cern/new-piece-matter-antimatter-puzzle/). The hypothetical parents here remain undiscovered.

For signed densities $b_V,b_D$ with opposite sources and negligible later transfer, adding their evolution equations gives

$$
\frac{d}{dt}\left[a^3(b_V+b_D)\right]=0.
$$

Conservation alone permits both excesses to disappear together. The two sectors must stop exchanging baryon number efficiently, and annihilation within each sector must remove most matched pairs. The [original hylogenesis paper](https://arxiv.org/abs/1008.2399) discusses these requirements and gives a benchmark with baryon yield $Y_B=(n_B-n_{\bar B})/s$ near $9.45\times10^{-11}$ for chosen parameters. Here $s$ denotes entropy density. The benchmark illustrates a possible magnitude.

## How much mass must survive?

![Illustrations of two possible dark species](pair.png)

Assume one stable particle of each type, $Y$ and $\Phi$, survives per net visible baryon, with no other appreciable dark matter. Each may carry baryon number $-1/2$ in this example. Approximating the ordinary mass per baryon by the proton mass gives

$$
R=\frac{\Omega_{\rm DM}}{\Omega_b}\simeq\frac{m_Y+m_\Phi}{m_p}.
$$

The [Planck 2018 analysis](https://arxiv.org/abs/1807.06209) gives rounded physical densities of 0.120 and 0.0224 in the standard model of cosmology. Their ratio is about 5.36. With $m_p=0.93827$ GeV in natural units, the **required mass sum** is approximately 5.03 GeV. Equal masses would give about 2.51 GeV each. A single-species model with one survivor per baryon would instead require a single mass near 5.03 GeV.

The observed ratio went into this calculation. Matching it by choosing the masses cannot count as an independent prediction.

[Next · How can we test it?](evidence.md)

