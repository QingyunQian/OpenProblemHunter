"""Replacement entry point. The old global proof is withdrawn."""
import runpy
from pathlib import Path
runpy.run_path(str(Path(__file__).with_name('exclusion.py')),run_name='__main__')
