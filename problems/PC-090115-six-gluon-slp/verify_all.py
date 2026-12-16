"""Offline polynomial audit and byte-for-byte reproduction of the submitted DAGs."""
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
reference = root / "reference" / "challenger_submission.json"
result = (root / "submission.json").read_bytes()
runpy.run_path(str(root / "audit.py"))["audit"](reference.read_bytes(), result)
with TemporaryDirectory() as tmp:
    output = Path(tmp) / "submission.json"
    subprocess.run([sys.executable, "-IS", str(root / "generate.py"),
                    str(reference), str(output)], check=True)
    if output.read_bytes() != result:
        raise ValueError("reproduction mismatch")
print("Exact offline replay passed.")
