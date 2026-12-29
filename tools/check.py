"""Check archive structure. Optionally run the offline labs and the final model tests."""
import argparse
import ast
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
RESEARCH = ROOT / "research"


def check_archive():
    steps = sorted(RESEARCH.glob("[0-9][0-9]-*/README.md"))
    assert [int(p.parent.name[:2]) for p in steps] == list(range(1, 50))
    for p in ROOT.rglob("*.py"):
        if not set(p.relative_to(ROOT).parts) & {".venv", ".git", "__pycache__"}:
            ast.parse(p.read_text(encoding="utf8"), filename=str(p))
    errors = []
    for p in [*ROOT.glob("*.md"), *RESEARCH.rglob("*.md")]:
        for link in re.findall(r'\]\(([^)\n]+)\)', p.read_text(encoding="utf8")):
            url = urlsplit(link.strip("<>"))
            if not url.scheme and url.path and not (p.parent / unquote(url.path)).exists():
                errors.append(f"{p.relative_to(ROOT)} -> {link}")
    if errors:
        raise ValueError("Missing local links\n" + "\n".join(errors))
    labpage = (ROOT / "labs.html").read_text(encoding="utf8")
    labs = list(RESEARCH.rglob("*.html"))
    for page in labs:
        assert page.relative_to(ROOT).as_posix() in labpage, page
    source = RESEARCH / "48-bounce/base.csv"
    assert source.read_bytes() == (RESEARCH / "49-consistency/base.csv").read_bytes()
    with source.open(encoding="utf8") as data:
        rows = list(csv.DictReader(data))
    assert (len(rows), sum(float(r["min"]) > 0 for r in rows),
            sum(float(r["max"]) < 0 for r in rows)) == (8192, 2981, 2936)
    print(f"PASS | {len(steps)} steps, {len(labs)} labs, local links, Python syntax and Step 48 counts.")


def check_labs():
    tests = sorted(RESEARCH.rglob("check*.js"))
    for test in tests:
        subprocess.run(["node", test.name], cwd=test.parent, check=True, timeout=90)
    print(f"PASS | {len(tests)} JavaScript checks.")


def check_physics():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg")
    with tempfile.TemporaryDirectory() as tmp:
        for step, scripts in [("48-bounce", ["verify.py"]), ("49-consistency", ["test49.py", "settle.py"])]:
            folder = shutil.copytree(RESEARCH / step, Path(tmp) / step)
            for script in scripts:
                subprocess.run([sys.executable, script], check=True, cwd=folder, env=env)
    print("PASS | Step 48 verification and Step 49 numerical refits and settling.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization so assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labs", action="store_true")
    parser.add_argument("--physics", action="store_true")
    args = parser.parse_args()
    check_archive()
    if args.labs:
        check_labs()
    if args.physics:
        check_physics()
