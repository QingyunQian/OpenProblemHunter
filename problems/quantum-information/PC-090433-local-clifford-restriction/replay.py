"""Check the four saved transcripts, standard library only.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) |
https://github.com/QingyunQian | QingyunQian | solver
"""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def replay():
    for name in ("transfer", "word", "higher", "blocks"):
        script = HERE / ("check_" + name + ".py")
        out = subprocess.check_output([sys.executable, "-IB", "-Werror", str(script)], cwd=HERE)
        if out != (HERE / (name + ".txt")).read_bytes():
            raise RuntimeError("transcript mismatch in " + name)
        print(name, "identical", flush=True)


if __name__ == "__main__":
    replay()
