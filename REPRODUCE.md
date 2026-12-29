# Reproduce a calculation

[Overview](README.md) · [Study index](research/README.md) · [Findings](FINDINGS.md)

## Quick checks

Run from the project root using Python 3.10 or later. These commands use the standard library.

```bash
python calculate.py
python tools/check.py
```

The archive check parses the Python files, verifies the sequence of 49 studies, resolves local Markdown file links, checks offline lab coverage, and recounts the Step 48 grids used in Step 49. It does not check external websites or certify the physics.

## Repeat the final numerical tests

Use Python 3.11 or later with a compatible scientific Python environment. Python 3.12 is a convenient choice. The recorded Step 49 package versions are in its [research note](research/49-consistency/README.md).

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python tools/check.py --physics
```

In Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1` in place of the source command. The checks run in temporary copies of Steps 48 and 49. They use the archived grids, verify the bounce identities, repeat the three fitted examples and test both initial directions. For a new draw of the spatial ensemble, follow [Step 48](research/48-bounce/README.md) in a separate working copy. Generators may overwrite local outputs. The baseline uses fixed random seeds, but numerical libraries and floating point order can affect the last digits.

| Check | Expected result |
| --- | --- |
| Step 48 unbiased signs | 2,981 positive, 2,936 negative and 2,275 mixed |
| Step 49 required mass contribution | Approximately 0.35347 eV |
| Step 49 conditional ceiling | Approximately 0.33949 of the target |
| Step 49 homogeneous trajectories | The two initial directions reverse the final sign. Zero data stay zero. |

## Interactive pages and earlier experiments

Open [labs.html](labs.html) in an extracted copy. Keep the research directory beside it. To exercise the supplied JavaScript checks with Node.js, run `python tools/check.py --labs`. All 36 scripts use simulated page controls. The portal mixing test also compares the outputs with 12 numerical reference rows. These checks do not assess browser layout.

Each study keeps its own relative paths. Change into its directory before running its instructions. Some simulations need a C++17 compiler and a Unix-like environment to build local libraries. Compiled binaries are excluded. Python dependencies are listed in [requirements.txt](requirements.txt). Many experiments can run without the full set.

After adding or renaming a study, run `python tools/catalog.py` to regenerate both [the study index](research/README.md) and [the lab launcher](labs.html). Run `python tools/check.py` before committing.
