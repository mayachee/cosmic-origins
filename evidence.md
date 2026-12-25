[Contents](README.md) · Chapter 4

# How could we tell whether the idea is right?

![Illustration of a shared origin for two populations](origin.png)

Finding a dark particle would answer one question. Establishing where it came from would require a further chain of evidence.

## 1 · Predict the mass without using the abundance

A dark version of the strong force could bind dark quarks into a composite particle. This is a separate model family from the two-particle example in Chapter 3. For a simplified SU(3) theory with $N_f$ light quark flavors, one-loop running suggests a characteristic scale

$$
\Lambda=M\exp\left[-\frac{2\pi}{b_0\alpha(M)}\right],
\qquad b_0=11-\frac{2N_f}{3}.
$$

Keep the same reference energy $M$ and coupling 0.1 in each sector, with six ordinary flavors. Changing the number of dark flavors gives the following illustrative ratios.

| Dark flavors | 6 | 5 | 4 | 3 | 2 | 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dark / ordinary scale | 1.00 | 2.18 | 4.20 | 7.35 | 11.90 | 18.09 |

Equal parameters give equal scales. Small changes matter exponentially. Real quark thresholds and strong binding complicate the relation between this scale and a particle mass. A theory would also have to fix the number of survivors.

For example, [Bai and Schwaller](https://arxiv.org/abs/1306.4676) use a number ratio of 79/56. Their approximate mass of 3.5 GeV gives 5.26 if combined with 0.93827 GeV for the proton. The paper quotes about 4.9 for model E. The rounded inputs do not reproduce that value exactly. Claiming percent-level agreement would overstate this estimate. See [a later reassessment](https://arxiv.org/abs/2210.11011) and [an alternative approach](https://arxiv.org/abs/2404.05999).

## 2 · Look for an interaction

![Imagined xenon recoil signal](xenon.png)

A xenon experiment looks for energy deposited by a recoiling nucleus. Background processes can imitate a candidate signal. The proposed reaction below is a different search, in which a proton disappears and a pion emerges.

![Hypothetical dark particle interacting with a proton](collision.png)

In the two-species model, consider $Y+p\to\bar\Phi+\pi^+$ and $\Phi+p\to\bar Y+\pi^+$. Neglect initial motion and use a free proton with $c=1$. Energy and momentum conservation fix the energy and momentum of the outgoing pion for incoming mass $m_i$ and outgoing dark mass $m_f$.

$$
E_\pi=\frac{(m_p+m_i)^2+m_\pi^2-m_f^2}{2(m_p+m_i)},
\qquad p_\pi=\sqrt{E_\pi^2-m_\pi^2}.
$$

| Assumed masses in GeV | Pion momenta in MeV in natural units |
| --- | --- |
| 2.5132 and 2.5132 | Both near 801 |
| 2.6132 and 2.4132 | Around 948 and 645 |

These are synthetic examples. Both channels must be allowed and frequent enough to resolve. Interchanging the masses interchanges the peaks. At equal masses they merge.

### Reverse the calculation

Write $S=m_Y+m_\Phi$, $D=m_Y-m_\Phi$, $U=E_1+E_2$, $V=E_1-E_2$. Adding and subtracting the two energy equations gives

$$
D=\frac{V(S+2m_p)}{2(S+m_p)-U},
$$

$$
(2m_p-U)S=2m_pU-2(m_p^2+m_\pi^2)+VD.
$$

The [calculation script](calculate.py) solves these equations for the example. Raising both rounded momenta by 10 MeV shifts the inferred sum from about 5.02 to 5.58 GeV. Nuclear motion, detector response and background modelling matter. A [neutron portal analysis](https://arxiv.org/abs/2511.18722) discusses these limitations. [Super-Kamiokande’s pion search](https://doi.org/10.1103/gwc6-55bg) found no significant excess for the decay modes it tested.

## 3 · Test a common origin

```mermaid
flowchart TD
    A["Measure masses and reaction rates"] --> B["Calculate survival during expansion"]
    C["Specify initial conditions and CP violation"] --> B
    B --> D["Predict both absolute abundances"]
    E["Independent cosmological observations"] --> F{"Do both values agree?"}
    D --> F
    F -->|No| G["Reject or revise those assumptions"]
    F -->|Yes| H["Check a further independent signal"]
```

A measured mass sum far from 5.03 GeV would challenge the one-pair-per-baryon example if these particles made up all dark matter. Agreement would leave other production histories possible. The stronger test is to predict the absolute baryon excess and dark abundance from independently measured physics, including any processes that erase the excess.

[Return to the six questions](README.md)

