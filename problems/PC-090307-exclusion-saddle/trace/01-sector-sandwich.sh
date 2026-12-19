cat > check.py <<'PY'
"""Finite spin-sector sandwich. Python 3, standard library."""
from fractions import Fraction as F
from math import comb,log,exp
a,b,r=F(1,4),F(3,4),F(7,25)
w=F(24,25)
assert w*w+r*r==1
A,B,C,D=a*w,1-a,b,1-b
t=log(B/D)/log(B*C/(A*D))
s=log((t/(1-t))*float(D/C))/log(A*D/(B*C))
Z=float(A)**s*float(C)**(1-s)+float(B)**s*float(D)**(1-s)
assert 0<s<1 and t<.5
assert (C/2)*D < F(8,25)**2
q=(1-r/3)/w
assert q<1
print("type, tilt, E, global ceiling", t,s,-log(Z),-log(3*float(min((A/2)**2*B,(C/2)**2*D))**(1/3)))
assert abs(log(Z)-(-t*log(t)-(1-t)*log(1-t)+t*log(A)+(1-t)*log(B)))<1e-14
for n in [8,16,32,64,128,256,512,1024]:
    # Bounds on six times the exclusion error including an extra state >= .32 I.
    l=0.0
    u=0.0
    for m in range(n+1):
        ca=A**m*B**(n-m)
        cb=C**m*D**(n-m)
        mult=comb(n,m)
        total=0
        ua,ub=float(ca*mult),float(cb*mult)
        h=1
        for j in range(m//2+1):
            k=m-2*j
            d=h*(k+1)**2//(m-j+1)
            assert h*(k+1)**2%(m-j+1)==0
            total+=d
            u+=(d/2**m)*min(ua*float(q)**k,ub)
            if k<=1:
                l+=float(F(mult*d,2**m)*min(ca*((1-r)/w)**k,cb,(F(8,25)**n)*2**m))
            h=h*(m-j)//(j+1)
        assert total==2**m
    assert 0<l<=u
    print("n, scaled lower, scaled upper",n,l*n*n/Z**n,u*n*n/Z**n)

PY
python3 -IB check.py
