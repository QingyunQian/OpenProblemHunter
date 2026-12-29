"""Replay all ten finite tests and compare their exact standard output."""

from pathlib import Path
import subprocess
import sys


if sys.version_info < (3, 10):
    raise RuntimeError("Python 3.10+ required")
if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(__file__).resolve().parent
for name in ("thresholds", "branching", "depth", "overlap", "frames", "power",
             "cuts", "quotient", "deletion", "transfer"):
    test = "check_" + name + ".py"
    reference = ("threshold" if name == "thresholds" else name) + "_checks.txt"
    run = subprocess.run([sys.executable, "-B", "-Werror", test],
                         cwd=root, stdout=subprocess.PIPE, check=True)
    if run.stdout != (root / reference).read_bytes():
        raise RuntimeError(f"{test} output differs from {reference}")
    print(test, "matches", reference, flush=True)
print("PASS")
