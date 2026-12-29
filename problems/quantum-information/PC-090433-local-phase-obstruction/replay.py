"""Compare all saved tests with fresh subprocess outputs."""
from pathlib import Path
import subprocess
import sys

if sys.version_info < (3, 10) or not __debug__:
    raise RuntimeError("Python 3.10+ and assertions required")
root = Path(__file__).resolve().parent
for folder, topic in [("special", "lines"), ("special", "pairing"),
                      ("multi", "multilinear"), (".", "phases"), (".", "values")]:
    path = root / folder
    result = subprocess.run([sys.executable, "-IB", "-Werror", f"check_{topic}.py"],
                            cwd=path, stdout=subprocess.PIPE, check=True)
    if result.stdout != (path / f"{topic}.txt").read_bytes():
        raise RuntimeError(f"Saved output differs for {topic}")
    print(topic, "output matches", flush=True)
print("PASS")
