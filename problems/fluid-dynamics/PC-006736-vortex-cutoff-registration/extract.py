"""Extract marker displacements and normalized tail contours from arXiv:2202.01364.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import hashlib, subprocess, tempfile, sys
import xml.etree.ElementTree as ET
import numpy as np

src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='069ff9d8eb3bbb6985b6d1e71d680366168d3adbca5a7bb35cecf8ff62ce59dc'
def curves(page):
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'panel.svg'
        subprocess.run(['pdftocairo','-f',str(page),'-l',str(page),'-svg',str(src),str(path)],check=True)
        return [v for v in ET.parse(path).iter() if v.get('d') and v.get('stroke')]
# Extract y coordinate from the first stroke of each symbol.
markers=[]
for v in curves(3):
    d=v.get('d').split()
    if v.get('stroke') in ('rgb(100%, 0%, 0%)','rgb(0%, 0%, 100%)','rgb(0%, 100%, 0%)',
                            'rgb(100%, 0%, 100%)','rgb(100%, 50.193787%, 0%)'):
        if 3750<float(d[1])<5300 and 4710<float(d[2])<5700 and abs(float(d[1])-5114)>35:
            markers.append(float(d[2]))
a=np.array(markers).reshape(-1,5)
assert a.shape==(10,5)
# log10 vertical ticks at 1,10. Shape offsets cancel against same series.
print('kind,row,x1,x2,x3,x4,x5')
for j,row in enumerate(a):
    print('gradient,%d,'%j+','.join('%.7f'%v for v in 10**((row-row[-1])/(5358.398438-4777.460938))))
for color,group in [('rgb(100%, 0%, 0%)','high'),('rgb(0%, 0%, 100%)','low')]:
    curves_sorted=[]
    for v in curves(4):
        if v.get('stroke')!=color or len(v.get('d'))<450:
            continue
        tokens=v.get('d').split()
        assert set(tokens[::3])<={'M','L'}
        x,y=np.array(tokens).reshape(-1,3)[:,1:].astype(float).T
        x=(x-3530.46875)*.5/(5493.203125-3530.46875)
        y=-14+16*(y-6133.515625)/(7356.328125-6133.515625)
        xs=[]
        for level in range(-7,-12,-1):
            indices=np.where((y[:-1]>level)&(y[1:]<=level))[0]
            j=indices[0]
            xs.append(x[j]+(x[j+1]-x[j])*(level-y[j])/(y[j+1]-y[j]))
        curves_sorted.append(xs)
    assert len(curves_sorted)==4
    for k,row in enumerate(sorted(curves_sorted,reverse=True)):
        print('%s,%d,'%(group,k)+','.join('%.7f'%v for v in row))
