# SPDX-License-Identifier: Apache-2.0
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import gm
from gm import np,norm,ids,initial,pairing,inputs,mult
from path import certificate
certificate()
G,P,J=inputs()
# A holomorphic period is orthogonal to the first derivatives but not to all second derivatives.
v=initial(0)[0]
I=pairing()
assert abs(v@I@v)<1.e-11 and (v@I@v.conj()).real>0
for k in (4,8):
    C=initial(k)
    assert norm(v@I@C.T)<1.e-9 if k==4 else norm(v@I@C.T)>.0001
print('Fermat and primitive pairing checks passed')
p=gm.march()
q=gm.march(p=29,step=.18,offset=.001,ns=9,alternate=True)
err=norm(p-q)
assert err<2.e-8
print('max difference under refinement < 2e-8')
print('label real imaginary, including volume normalization')
for j,t in zip(ids,q):print('%2d % .8f % .8f'%(j,t.real,t.imag if abs(t.imag)>1e-10 else 0.))
print('H  0  0')
