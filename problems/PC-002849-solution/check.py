# SPDX-License-Identifier: Apache-2.0
"""A finite-mode diagnostic of the rank-one return used in the proof."""
from math import pi,cos,sin,sqrt
from itertools import product
k=(7,-4,2)
a=(4,7,0)
b=(0,1,2)
def dot(m,x):
    return sum(t*u for t,u in zip(m,x))
def length(x):
    return sqrt(dot(x,x))
w=tuple(i+sqrt(2)*j for i,j in zip(a,b))
assert dot(k,a)==dot(k,b)==0
# Cosines, one sign per pair. Retain the two resonant multiples separately.
modes=[(m, .3**sum(map(abs,m))) for m in product(range(-3,4),repeat=3)
       if m>(0,0,0)]
assert all(abs(dot(m,w))>.01 for m,c in modes)
eps=.62
d=1.7
x0=[.03,-.04,.02]
p,q=1,1
for n in range(1,19):
    if n in (6,10,14,18):
        t=2*pi*q
        # omega*t modulo the integer turns, with cancellation avoided
        diff=2*pi*(2*q*q-p*p)/(sqrt(2)*q+p)
        dx=[j*diff for j in b]
        # Resonant potential .2 cos(phase) + .025 cos(2 phase).
        lo,hi=0.,.5
        for _ in range(80):
            z=(lo+hi)/2
            if eps*t*(.2*sin(z)+.05*sin(2*z))*length(k)<d:
                lo=z
            else:
                hi=z
        x=[o+i*(z-dot(k,x0))/dot(k,k) for i,o in zip(k,x0)]
        assert length([l-r for l,r in zip(x,x0)])<.06
        y=dot(k,x)
        actual=[j*eps*t*(.2*sin(y)+.05*sin(2*y)) for j in k]
        bound=0.
        for m,c in modes:
            rad=dot(m,w)
            scalar=eps*c*(cos(dot(m,x))-cos(dot(m,x)+dot(m,dx)))/rad
            actual=[v+scalar*j for v,j in zip(actual,m)]
            bound+=eps*c*abs(dot(m,dx))*length(m)/abs(rad)
        err=length([v-d*j/length(k) for v,j in zip(actual,k)])
        print("q=%d  return %.7e  kick error %.5e  bound %.5e"%(q,length(dx),err,bound))
        assert err<bound
    p,q=p+2*q,p+q
assert err<1.e-5
