# Cosmic Origins

[Open the illustrated guide (PDF)](Cosmic-Origins-Visual-Guide.pdf)

[Read the conversation archive](CONVERSATION.md) · [Check the calculations](calculate.py)

The archive follows the questions in order, from the first six mysteries to the discussion of time zero. It includes the worked examples, illustrations and later corrections. The four chapters below offer a shorter route through the physics.

**Was the Big Bang the first instant of time? Could the same process have produced ordinary matter and dark matter?**

![A possible transition from contraction to expansion, with the bounce marked at zero](bounce.png)

Reading this image from left to right means moving forward in time. The width represents how distances change. The bright middle marks the instant a hypothetical contraction reverses. **Choosing that moment as zero is a convention.** The picture cannot tell us whether there was a previous universe.

## Explore the questions

| Chapter | What you can work out |
| --- | --- |
| [1 · What is matter?](matter.md) | Follow an atom down to its fields. Distinguish dark matter, antimatter and dark energy. |
| [2 · What happened at zero seconds?](time.md) | Compare four ideas and calculate the instant of a quantum bounce. |
| [3 · Why did matter survive?](asymmetry.md) | Count the particles left after annihilation and derive a conditional mass estimate. |
| [4 · How would we know?](evidence.md) | Trace a detector signal back to a proposed interaction and test the assumptions. |
| [5 · Reproduce the numbers](calculate.py) | Change a parameter and see which conclusions depend on it. |

Run **python calculate.py** from this directory with Python 3.9 or later. It uses only the standard library. The calculations use published estimates and illustrative inputs. No detector data are bundled.

## What connects these questions?

```mermaid
flowchart TD
    A["Hot, dense early universe"] --> B["Cooling and expansion"]
    B --> C["Light nuclei and later atoms"]
    C --> D["Stars and galaxies"]
    E["Possible earlier contraction"] -.-> F["Quantum bounce"]
    F -.-> G["Inflation and reheating"]
    G -.-> A
    H["Proposed heavy particle decays"] -.-> I["Surviving ordinary matter"]
    H -.-> J["Surviving dark particles"]
    I --> C
    J -.-> K["Dark matter halos"]
    K --> D
```

Solid arrows summarize familiar physical links. Dashed arrows mark proposed mechanisms in this particular history. A bounce could occur without the dark particles described here. A common origin for matter and dark matter could work without a bounce.

**How to read the illustrations.** These 18 images are artistic interpretations created for these notes. Gold often represents ordinary matter, cyan antimatter and violet a hypothetical dark sector. The colors, glowing trails, particle shapes and apparent sizes are visual aids. No image is a detector event or telescope observation.

Start with [the difference between matter and energy](matter.md) or go directly to [the bounce calculation](time.md).


## Further research

[Can this closed universe keep bouncing?](cycles.md) An interval calculation checks a repeating solution and tests why it is unstable.

[What happens when the scalar reverses at each bounce?](oscillations.md) Compare 100 returns with escape into sustained expansion.

[Can a quantum field end the cycles?](quantum_cycle.md) A finite oscillator experiment with a matched control and checks on the energy available for reheating.

[Can the escaping model reheat?](reheat.md) A bound on ordinary damping, a conditional vacuum decay model and a test of radiation dominance in closed space.

[Can one parent produce two matter excesses?](late_decay.md) A late-decay calculation with particle supply, entropy dilution and zero-bias controls.

[Could Super-Kamiokande see the signal?](pion_test.md) Pion energy, interaction rates and the difference between ordinary and dark matter induced decay.

[Could liquid argon test the same particles?](other_tests.md) Compare nuclear recoils, thermal contact, neutron-star capture and collider signals.
