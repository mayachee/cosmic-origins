# Cosmic Origins

**Can the same early process explain ordinary matter and dark matter? Could time emerge from a quantum state?**

An independent research notebook with 49 numbered studies, six related dark sector studies and 36 offline experiments. The project grew from an AI-assisted physics conversation. It includes derivations, simulations, unsuccessful hypotheses and the assumptions behind each result.

[Read the Q&A](CONVERSATION.md) · [Browse all studies](research/README.md) · [Illustrated guide (PDF)](Cosmic-Origins-Visual-Guide.pdf) · [Run the checks](REPRODUCE.md)

![Artist’s illustration of a hypothetical transition from contraction to expansion](bounce.png)

*The center marks the smallest size in a hypothetical bounce. Choosing that instant as time zero does not establish when time began.*

## Start with a question

| Question | First read | Experiment or calculation |
| --- | --- | --- |
| What is dark matter? | [Matter, particles and fields](matter.md) | [What could a detector measure?](research/portals/abundances/) |
| What is dark energy? | [The six questions](research/12-boundary/QUESTIONS.md) | [What the starting conditions assume](research/12-boundary/) |
| Can quantum theory describe gravity? | [Quantum cycles](quantum_cycle.md) | [Quantum volume and records](research/19-geometry/) |
| What happened at time zero? | [Four ideas about the beginning](time.md) | [A bounce and the arrow of time](research/30-bounce-test/) |
| Why did matter survive? | [Counting the survivors](asymmetry.md) | [Testing the amount against neutrino constraints](research/49-consistency/) |
| Can space and time emerge? | [An internal clock](research/01-clock/) | [Why three dimensions?](research/02-dimension/) |

## The strongest test so far

A model can explain how one region acquires a preference for matter and still fail to explain **how much** survives. The last three studies test different parts of that problem.

| Test | Result | What limits the claim |
| --- | --- | --- |
| [47 · Reverse the force](research/47-reversal/) | Earlier motion can carry a preference past a reversal. | The direction of the first push was chosen. |
| [48 · Remove the bias](research/48-bounce/) | Of 8,192 grids, 2,981 favored matter throughout and 2,936 favored antimatter throughout. The remaining 2,275 were mixed. | The signs are equally likely by symmetry. The simulation samples a finite grid. |
| [49 · Check the amount](research/49-consistency/) | At the original reheating scale, a generous neutrino mass limit permits at most **33.95%** of the target excess in this model. | The bound depends on a simplified neutrino interpretation, a cosmological mass limit and the assumed decay law. |

![The sign counts and a separate conditional upper bound on the baryon yield](research/49-consistency/matter-test.png)

Three adjusted examples reproduce the target by fitting parameters. The data do not single out one of them. [See the comparison with published theory](FINDINGS.md) and [inspect the fitted values](research/49-consistency/refits.csv).

## Explore locally

Download the repository with **Code → Download ZIP**, extract it and open **[labs.html](labs.html)** in a browser. The searchable catalog works offline. On GitHub, HTML links display source code.

For a quick calculation from the project root, run the following with Python 3.10 or newer.

```bash
python calculate.py
python tools/check.py
```

The [reproduction guide](REPRODUCE.md) covers the numerical tests, JavaScript checks and optional C++ experiments.

## Earlier investigations

- **Cosmic dynamics** · [Repeated bounces](cycles.md) · [Scalar reversals](oscillations.md) · [Quantum escape](quantum_cycle.md) · [Reheating](reheat.md)
- **Shared particle production** · [Late decays](late_decay.md) · [Steps 33–36 illustrated](COSMIC-ORIGINS-33-36.md) · [Full numerical series](research/README.md)
- **Experimental evidence** · [What would count as confirmation?](evidence.md) · [Pion searches](pion_test.md) · [Other detector tests](other_tests.md)

## Scope and contributions

These studies use different assumptions. The illustrations are conceptual, and the numerical data are model outputs. The project has not identified a dark particle, established a cosmic bounce or derived the observed matter excess from first principles.

[How to reproduce or challenge a result](CONTRIBUTING.md) · [Early illustrated discussion](DISCUSSION.md)
