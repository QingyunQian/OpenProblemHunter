from fractions import Fraction as F
from math import factorial as fac, lcm, comb
from ast import literal_eval
from pathlib import Path
c=literal_eval(Path(__file__).with_name("weights").read_text())
assert len(c)==256 and all(type(i)==int for i in c)
s=1024
edges=[1+32*i for i in range(257)]
N=F(sum(x*x for x in c),32)
L=lcm(*range(1,451))
def m(j,v):
    return (L//(j+1))*sum(y*(b**(j+1)-a**(j+1)) for a,b,y in zip(edges,edges[1:],v))
M=[m(j,c) for j in range(442)]
H=sum(F((-1)**(n//2+1)*2*sum((-1)**k*comb(n,k)*M[2*k]*M[2*(n-k)+1] for k in range(n+1)),L**2*s**(2*n+3)*fac(n+1)) for n in range(0,221,2))/N
A=F(m(0,list(map(abs,c))),L*s)
B=F(m(1,list(map(abs,c))),L*s*s)
R=2*A*B/N*F(65**222,fac(223))
assert H>R
# 3.14159 < pi < 3.14160
lo=(H-R)/F("3.14160")
hi=(H+R)/F("3.14159")
assert lo>F("0.03418") and hi<F("0.034181")
loss=(F(1,1000)*A*A+2*F(1,2000)*A*B)/N/F("3.14159")
print(float(lo),float(hi),float(R),float(loss),float(lo-loss))
assert lo-loss>F("0.0314")
