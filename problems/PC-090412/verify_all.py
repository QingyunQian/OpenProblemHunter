"""Run with Python 3 and assertions enabled. Check coverage, individual integer witnesses, and regression examples."""

from pathlib import Path
import subprocess, sys, os

if not __debug__:
    raise RuntimeError("Run without -O")
os.chdir(Path(__file__).resolve().parent)
for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"


def invoke(*args):
    p = subprocess.run(
        [sys.executable, *args], check=True, text=True, capture_output=True
    )
    print(p.stdout, end="", flush=True)
    return p.stdout.splitlines()


for sig, left in [
    ("1122444", "33333433"),
    ("1222344", "33333433"),
    ("1223444", "33333343"),
]:
    lines = invoke("batch.py", sig, "x", "puncture", "scs", "check")
    import ast

    profiles = set(ast.literal_eval(lines[0].split(" ", 1)[1]))
    ok = {x.split()[2] for x in lines if x.startswith("EXACT " + sig + " ")}
    assert len(profiles) == 12 and len(ok) == 11 and profiles - ok == {left}
    invoke("control.py", sig, "x", "puncture", "scs")
print("PASS 33 integer certificates and 3 numerical positive controls")
