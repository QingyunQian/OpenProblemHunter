"""Emit one input for the proposal checker, preserving the written decimals."""
import json
from pathlib import Path
files = Path(__file__).with_name('submission')
config = {}
for n in (6250, 7500, 8750, 10000):
    rows = (files / f'n{n}.txt').read_text('ascii').splitlines()
    if len(rows) != n:
        raise ValueError('unexpected row count')
    config[str(n)] = [row.split() for row in rows]
print(json.dumps(config, separators=(',', ':')))
