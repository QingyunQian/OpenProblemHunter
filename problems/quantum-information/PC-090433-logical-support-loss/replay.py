"""Replay the finite checks with the active Python interpreter."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for stem in ("support", "sixth", "entropy", "rank"):
    result = subprocess.check_output(
        [sys.executable, "-IB", "-Werror", "check_" + stem + ".py"], cwd=root)
    target = (root / (stem + ".txt")).read_bytes()
    if result != target:
        raise RuntimeError(f"output mismatch in {stem}: {result!r}")
    print(stem, "matches")
print("PASS")
