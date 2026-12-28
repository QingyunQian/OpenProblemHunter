"""Reproduce the checks for the revised argument."""
from pathlib import Path
from runpy import run_path

for file in ('check_box.py', 'verify_singlets.py'):
    print(file, flush=True)
    run_path(str(Path(__file__).with_name(file)), run_name="__main__")
