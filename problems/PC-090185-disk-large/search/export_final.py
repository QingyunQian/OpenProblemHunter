"""Round the selected expanded solutions strictly into the unit disk."""
import numpy as np
from pathlib import Path
import sys

def export(n):
    f = 'merged.txt' if n == 10000 else f'imp{n}-{n}.txt'
    a = np.loadtxt(f)
    if a.shape != (n,2) or not np.all(np.isfinite(a)):
        raise ValueError(f)
    np.savetxt(f'final/n{n}.txt',a*(1-1.5e-15),fmt='%.17f')

if __name__=='__main__':
    Path('final').mkdir(exist_ok=True)
    for n in map(int,sys.argv[1:] or (6250,7500,8750,10000)):
        export(n)
