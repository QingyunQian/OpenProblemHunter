"""Revision checks. Requires Python 3.8+ and enabled assertions."""
import runpy
from pathlib import Path
for name in ("certify.py","integrate.py"):
    runpy.run_path(str(Path(__file__).with_name(name)),run_name="__main__")
