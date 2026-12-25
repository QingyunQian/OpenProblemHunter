# SPDX-License-Identifier: Apache-2.0
from math import sqrt, sin, cos, pi
def inner(x,y):
    return sum(a*y.get(i,0.) for i,a in x.items())
def need(x):
    if abs(x)>1e-12: raise ArithmeticError(x)
for j in range(5):
    t=j*pi/16
    c,s=cos(t),sin(t)
    u=lambda k:{3*k:c,3*k+1:s}
    v=lambda k:{3*k:s,3*k+1:-c}
    B=[u(0)]+[{i:1.} for i in range(-6,0)]+[{3*k+2:1.} for k in range(17)]
    for k in range(1,17):
        for sign in (-1,1):
            B.append({i:x/sqrt(2) for i,x in {**u(k),**{h:a*sign for h,a in v(k-1).items()}}.items()})
    for l,x in enumerate(B):
        for h,y in enumerate(B):need(inner(x,y)-(l==h))
    diag=[inner(x,{i+1:a for i,a in x.items()}) for x in B]
    d=sum(diag)
    need(d-c*s); need(sum(map(abs,diag))-c*s)
    reset={i:sum(x.get(0,0)*x.get(i,0) for x in B)for i in range(-6,52)}
    need(inner(reset,reset)-1);need(reset[0]-1)
    prob=d*d/(d*d+inner(reset,reset))
    need(prob-sin(2*t)**2/(4+sin(2*t)**2))
    print('theta/pi',j/16,'P(0)',round(prob,10))
