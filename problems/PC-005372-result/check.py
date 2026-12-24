def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import sin,cos
bits=list(product([0,1],repeat=3))
signs=list(product([-1,1],repeat=3))
def char(r,s):return (-1)**sum(a for a,b in zip(r,s) if b<0)
def out(k):
    u=[sum(x*y for x,y in zip(s,k)) for s in signs]
    return [abs(sum(char(r,s)*complex(cos(x),-sin(x)) for s,x in zip(signs,u))/8)**2 for r in bits]
k=(.2,.3,.4)
v=out(k)
for r,t in zip(bits,v):
    q=1
    for x,b in zip(k,r):q*=(sin(x) if b else cos(x))**2
    check(abs(t-q)<1e-13)
for b in [0,v[0]/2,v[0],(1+v[0])/2,1]:
    m=[v[0]-b]+[x+b/7 for x in v[1:]]
    d=[x-y+int(i==0) for i,(x,y) in enumerate(zip(m,v))]
    check(min(d)>-1e-12 and abs(sum(d)-1)<1e-12 and ((min(m)>=0)==(b<=v[0])))
    for n in (1,2,3):
        check(abs(sum(d[:2**(3-n)])-(1-b+(2**(3-n)-1)*b/7))<1e-12)
    print('transfer %.6f positive lift'%b,min(m)>=0)
