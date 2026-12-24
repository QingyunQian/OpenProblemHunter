# SPDX-License-Identifier: Apache-2.0
from math import pi,sin,cos,hypot
from cmath import exp
# Cross coefficient from the actual series-product encounter list.
for c in (0,1,.3+.4j,-1j):
    row=[(1,0),(0,c),(-1,0),(0,-c)]
    v=sum((row[j][1].conjugate()*row[i][0]-row[i][1].conjugate()*row[j][0])/(2j)
          for j in range(4) for i in range(j))
    assert abs(v+1j*c.conjugate())<1e-12
lo,hi=pi,1.5*pi
for _ in range(65):
    x=(lo+hi)/2
    if x*cos(x)-sin(x)<0:lo=x
    else:hi=x
root=(lo+hi)/2
print('first minimum',round(root,10))
for T in (1.,pi/2,2.,3.,7.):
    # Units G = Da = 1, Db = 0
    x=min(2*T,root)
    opt=T*(1+sin(x)/x)/2
    bound=T/2+sin(2*T)/4 if T<=pi/2 else pi/4
    N=5000
    samples=[T*(i+.5)/N for i in range(N)]
    scheduled=sum(cos(min(s,pi/2))**2 for s in samples)*T/N
    assert abs(bound-scheduled)<2e-6
    for g in (0,.25,.7,1,x/(2*T)):
        for det in (0,.8,2.,5.):
            nu=hypot(g,det/2)
            static=sum((1-(g*sin(nu*s)/nu)**2 if nu else 1) for s in samples)*T/N
            assert static+2e-6>=opt
            if g==x/(2*T) and det==0: assert abs(static-opt)<2e-6
    print('T',round(T,7),'static',round(opt,8),'scheduled',round(scheduled,8),'gain',round(opt-bound,8))
