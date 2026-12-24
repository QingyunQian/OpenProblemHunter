def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,sin,pi,exp,sqrt
from cmath import exp as ce
from itertools import product
from random import Random
rng=Random(92)
for k in range(80):
    rows=[[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(1+k%4)] for i in range(4)]
    t=sum(abs(x)**2 for r in rows for x in r)
    M=[[sum(x*y.conjugate() for x,y in zip(a,b))/t for b in rows] for a in rows]
    D=2*abs(abs(M[0][3])-abs(M[1][2]))
    for V in (2*abs(M[0][2]+M[1][3]),2*abs(M[0][1]+M[2][3])):
        check(V*V+D*D<=1+1e-12)
    for sign,j in ((1,0),(-1,1)):
        h=1.7
        pos=list(product((1,-1),(h,-h)))
        for s in (0,.1,.6):
            f=0j
            for i,(x,y) in enumerate(pos):
                for b,(u,v) in enumerate(pos):
                    f+=M[i][b]*ce(1j*s*(x-u+sign*h*(y-v))/sqrt(1+h*h)-2*(y-v-sign*h*(x-u))**2/(1+h*h))
            target=1+2*(M[j][3-j]*ce(2j*s*sqrt(1+h*h))).real
            check(abs(f-target)<=3*exp(-8*h*h/(1+h*h))+1e-12)
print("80 mixed and pure examples, 480 oblique marginal evaluations passed")
