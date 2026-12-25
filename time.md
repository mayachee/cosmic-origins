[Contents](README.md) · Chapter 2

# What happened at zero seconds?

**We do not know whether there was a first instant.** “Zero” can refer to the limit of a classical extrapolation, the beginning of a hot phase, or a turning point in a proposed model. Each gives a different meaning to “before”.

## How far can we trace cosmic history?

| Epoch | What the description rests on |
| --- | --- |
| Today, about 13.8 billion years into expansion | Measurements of expansion and the cosmic microwave background interpreted in a cosmological model |
| About 380,000 years | Neutral atoms form and light begins travelling freely over cosmic distances |
| First few minutes | Nuclear reactions produce light nuclei. Their abundances test the hot early universe |
| Around one second | A hot mixture of radiation and particles |
| Much earlier | Inflation could stretch small fluctuations to cosmic scales. Its starting conditions and duration remain model dependent |
| Planck scale | $t_P=\sqrt{\hbar G/c^5}\approx5.39\times10^{-44}$ seconds. A scale for quantum gravity, with no proof of a minimum time interval |

If we extrapolate a flat, radiation-dominated classical universe backwards, $\rho\propto a^{-4}$ and $H^2=8\pi G\rho/3$ in units with $c=1$. As the scale factor $a$ tends to zero, density and curvature diverge. This extrapolation signals a limit of the description. It cannot establish that nature attained infinite density.

## Four pictures with different jobs

### 1 · A quantum beginning

![Violet correlations resolving into a smooth blue geometry](quantum.png)

Could ordinary distances and clocks emerge from quantum relationships? If so, asking for a clock reading before those relationships gave rise to time might be ill-defined. This is a broad research question. It does not specify a unique initial state.

### 2 · The Big Bounce

![A continuous passage from contraction to expansion](contraction.png)

In a simple version of loop quantum cosmology, the high-density correction slows contraction. The width represents relative distances between observers moving with the cosmic expansion. The drawing does not imply that the entire universe has a finite outer edge.

### 3 · No past boundary

![A smooth geometric cap without a sharp tip](boundary.png)

The Hartle–Hawking proposal computes a quantum state using geometries that close smoothly toward the past. Imagine approaching a pole on a globe. The surface stays smooth even where the direction “farther north” ceases to apply. The dark area outside the illustrated cap has no physical meaning.

### 4 · Inflation and reheating

![Long waves transitioning into a hot population of particles](inflation.png)

Many inflation models explain observed features of primordial fluctuations. A field could drive accelerated expansion and later transfer energy to particles in a process called reheating. Inflation could follow a bounce, but it does not establish one. The four pictures are neither four consecutive stages nor mutually exclusive choices.

## A bounce we can calculate

Take a spatially flat, homogeneous universe with a free massless scalar field in effective loop quantum cosmology. Set $c=1$, define $H=\dot a/a$, and call the maximum energy density $\rho_c$. The assumed equations are

$$
H^2=\frac{8\pi G}{3}\rho\left(1-\frac{\rho}{\rho_c}\right),
\qquad \dot\rho=-6H\rho.
$$

The second equation implies $\rho a^6$ is constant. Choosing the bounce at $t=0$ and defining $t_B=(24\pi G\rho_c)^{-1/2}$ gives

$$
a(t)=a_B[1+(t/t_B)^2]^{1/6},
\qquad
\rho(t)=\frac{\rho_c}{1+(t/t_B)^2}.
$$

Differentiating the scale factor gives a useful check.

$$
H(t)=\frac{t}{3(t_B^2+t^2)},\qquad
H(0)=0,\qquad \dot H(0)=\frac{1}{3t_B^2}>0.
$$

The sign change is decisive. A zero expansion rate alone could also describe a universe about to collapse. Here the rate goes from negative to positive.

| Time in units of the bounce timescale | Relative scale | Fraction of maximum density | Motion |
| ---: | ---: | ---: | --- |
| −10 | 2.158 | 0.0099 | Contracting |
| −1 | 1.122 | 0.5 | Contracting |
| 0 | 1.000 | 1 | Turning point |
| 1 | 1.122 | 0.5 | Expanding |
| 10 | 2.158 | 0.0099 | Expanding |

The example does not explain an earlier turnaround, generate inflation by itself or establish the ultimate origin of existence. A useful test would look for a distinctive pattern of primordial fluctuations, compare it with alternatives and check whether the signal survives uncertainties in the starting quantum state.

### Sources

- [NASA · History of the universe](https://science.nasa.gov/universe/overview/)
- [Ashtekar, Pawlowski and Singh · Quantum Nature of the Big Bang](https://arxiv.org/abs/gr-qc/0602086)
- [Effective equations and pre-inflationary evolution](https://arxiv.org/abs/1812.11191)
- [Lehners · Review of the No-Boundary Wave Function](https://arxiv.org/abs/2303.08802)
- [Planck · Constraints on inflation](https://arxiv.org/abs/1807.06211)
- [Guillén and colleagues · Modelling possible bounce signatures](https://arxiv.org/abs/2605.14657)

[Next · Why did matter survive?](asymmetry.md)

