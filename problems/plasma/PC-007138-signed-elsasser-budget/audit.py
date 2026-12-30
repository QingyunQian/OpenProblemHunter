"""Check balance identities at printed precision and decompose the shell 3-to-6 slope."""
from pathlib import Path
import sys
import numpy as np
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('check.txt')
sections=p.read_text().split('N dt force_plane ')[1:]
assert len(sections)==2
for block in sections:
    rows=np.array([[float(x) for x in line.split()] for line in block.splitlines()[2:12]])
    assert np.array_equal(rows[:,0],np.arange(1,11))
    assert np.max(abs(rows[:,8:15].sum(1)-rows[:,3]))<1.e-5
    assert np.max(abs(rows[:,15:].sum(1)-1))<1.e-5
    E=rows[:,1]
    W=rows[:,6]*E
    pct=rows[:,15:]
    def slope(v):
        return np.log(v[5]/v[2])/np.log(2.)
    print('slopes all / omit weak / omit plane',slope(E),slope(E-W),slope(E*(1-rows[:,4])))
    contrib=(E[5]*pct[5]-E[2]*pct[2])/(E[5]-E[2])*slope(E)
    assert abs(contrib.sum()-slope(E))<1.e-5
    print('signed slope contributions, as in check.txt',np.round(contrib,5))
    blockE=block.split('band E3 E4 E5')[1].split('Global')[0].strip().splitlines()
    print('block 3-5',*[round(np.log(float(r.split()[-1])/float(r.split()[-3]))/np.log(5/3),4) for r in blockE])

for block in sections:
    tail=block.split('block E R/E R0/E Rw/E | band E3 E4 E5')[1].strip().splitlines()
    u=np.array([list(map(float,l.split())) for l in tail[:4]])
    print('force flag',block.split()[2],'3-5 slopes',np.log(u[:,-1]/u[:,-3])/np.log(5/3))
    print('last over first E3 E4 E5',u[-1,-3:]/u[0,-3:])
