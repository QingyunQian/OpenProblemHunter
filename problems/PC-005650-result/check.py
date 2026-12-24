# SPDX-License-Identifier: Apache-2.0
from cmath import exp,pi
from math import sqrt,log
D=3
X=[[int(i==j) for j in range(D)] for i in range(D)]
Z=[[exp(2j*pi*i*j/D)/sqrt(D) for j in range(D)] for i in range(D)]
def overlap(a,b):
    return abs(sum(x.conjugate()*y for x,y in zip(a,b)))**2
assert all(abs(overlap(a,b)-1/D)<1e-12 for a in X for b in Z)
v,loss=.97,.02
S=0
for basis in (X,Z):
    for i,w in enumerate(basis):
        probs=[(1-loss)*(v*overlap(w,u)+(1-v)/D) for u in basis]
        assert abs(sum(probs)+loss-1)<1e-12
        S+=probs[i]/(2*D)
for d in (1,2):
    bound=(1+sqrt(d/D))/2
    sys=.004+.004+.002
    cutoff=bound+sys+sqrt(log(1000)/20000)
    print('memory',d,'bound',round(bound,7),'visibility at zero loss',round((3*bound-1)/2,7))
    print('cutoff',round(cutoff,7),'expected',round(S,7),'worst mean',round(S-sys,7))
    assert S-sys>cutoff and cutoff<.937
