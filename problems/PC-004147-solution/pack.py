# SPDX-License-Identifier: Apache-2.0
"""Concatenate once each completed seed range is present."""
import numpy as np
from pathlib import Path
files=['series/%d-%d.dat'%(d,b) for d in [8,16,24,32,48,64,96,128] for b in (1,17,33)]
a=np.stack([np.loadtxt(f) for f in files])
assert a.shape==(24,80,14)
Path('blocks.dat').write_bytes(b''.join(Path(f).read_bytes() for f in files))
