"""Extract displayed traces as coordinates, from the cited arXiv manuscript.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import hashlib,re,subprocess,sys
import numpy as np
p=Path(sys.argv[1])
print('PDF',hashlib.sha256(p.read_bytes()).hexdigest())
def lines(page):
    raw=subprocess.check_output(['pdftocairo','-svg','-f',str(page),'-l',str(page),str(p),'-']).decode()
    for row in raw.splitlines():
        if not 'stroke-width="1.5"' in row:continue
        a=re.search(r' d="M ([ 0-9LM.-]+)"',row)
        if a:
            d=np.fromstring(a[1].replace('L',' ').replace('M',' '),sep=' ').reshape(-1,2)
            if len(d)>30: yield d
def get(page,pair):
    paths=list(lines(page))
    d=min(paths,key=lambda z:np.linalg.norm(z[0]-pair))
    assert np.linalg.norm(d[0]-pair)<.05
    return d.T
x,y=get(5,[56.0594,-175.9078])
volts=((x-166.858682)/22.195598,10**((y+56.782443)/43.12806))
x,y=get(5,[-1.0008,-238.6002])
motor=((x-166.858682)/22.195598,625+25*(y+262.466804)/(262.466804-233.821371))
x,y=get(5,[348.3259,-277.1908])
res=(4+(x-557.234591)/130.564,10*(y+267.886834)/(267.886834-236.132379))
x,y=get(14,[234.37509,229.26485])
freq=(2.8+(x-239.131744)/99.04,1160+20*(y-182.335228)/(221.122887-182.335228))
for name,d in zip(['V','motor','R','freq'],[volts,motor,res,freq]):
    idx=(d[0]>2.25)&(d[0]<=4.41)
    a=np.column_stack(d)[idx]
    print(name,len(a),a.min(0),a.max(0))
    np.savetxt(name+'.dat',a,fmt='%.8f')
