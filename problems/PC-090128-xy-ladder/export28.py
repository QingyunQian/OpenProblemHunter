"""Emit symmetry-compressed integer certificates. Requires the two NumPy trial vectors."""
import gzip
from pathlib import Path
import numpy as np
from fit28 import advance

def export():
    vec=[0]
    for depth in range(1,26):
        vec,_,_=advance(vec)
        if depth not in (22,25):
            continue
        a=np.load({22:'v22-8000-1000.npy',25:'v25-950-1000.npy'}[depth],allow_pickle=False)
        if len(a)!=len(vec):raise ValueError('size')
        if depth==22 and a[0]!=1:raise ValueError('normalization')
        name='odd' if depth%2 else 'even'
        with gzip.GzipFile(name+'.txt.gz','wb',mtime=0) as z:
            for x,f in zip(sorted(vec),a):
                b=round(float(f)*(1<<42))
                if b:
                    z.write(f'{x:x} {b}\n'.encode('ascii'))
        print(name,len(vec),flush=True)

if __name__=='__main__': export()
