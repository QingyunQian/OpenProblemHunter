# SPDX-License-Identifier: Apache-2.0
from math import pi,sin,cos,sqrt
for L in (1,2,5,10,32,100,512,2048):
    t=pi/(L+2)
    r=[sqrt(2/(L+2))*sin((j+1)*t) for j in range(L+1)]
    assert abs(sum(a*a for a in r)-1)<1e-12
    # Probability of a wrong sign for input |+>, summed block by block.
    p=(r[0]**2+r[-1]**2+sum((a-b)**2 for a,b in zip(r,r[1:])))/4
    s=sum(a*b for a,b in zip(r,r[1:]))
    assert abs(s-cos(t))<2e-12 and abs(sqrt(p)-sin(t/2))<1e-12
    F=4*sum((j-L/2)**2*a*a for j,a in enumerate(r))
    # In this family one can use exact output moments and no mean error.
    # Both centered input norms are 1/2.
    assert sqrt(p)*(sqrt(F)+1)>=.5-1e-12
    assert sqrt(F)<=L+1e-12
    print('L',L,'error %.10f'%sqrt(p),'sqrt(F)*error %.9f'%sqrt(p*F))
