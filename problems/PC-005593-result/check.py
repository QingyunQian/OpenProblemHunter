def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,tanh
from decimal import Decimal as F,getcontext
getcontext().prec=48
def test(N):
    b=c=0.
    for lo,width,mass in [(0.,.25,.01),(1.5,.5,.99)]:
        for i in range(N):
            v=(i+.5)/N
            w=lo+width*v
            p=mass/N*((15/8)*(1-v*v)**2 if lo==0 else 30*(v*(1-v))**2)
            b+=p/(1-w*w)
            c+=p*tanh(.05*w)/(w*(1-w*w))
    d=.075*pi/2
    check(b<-.319 and abs(c)<.054)
    def mul(A,B):return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)]for row in A]
    def add(A,B):return [[a+b for a,b in zip(x,y)]for x,y in zip(A,B)]
    def scale(A,h):return [[x*h for x in row]for row in A]
    b,c,d=map(F,(b,c,d))
    for eps in map(F,['1e-4','1e-5','1e-6','1e-7']):
        e=4*eps
        M=[[-e*d,-1,0,0],[1+e*b,-e*d,e*b,e*c],[e*d,0,0,0],[0,0,0,0]]
        S=scale(M,1000/eps/2**36)
        E=P=[[int(i==j) for j in range(4)]for i in range(4)]
        for k in range(1,16):
            P=scale(mul(P,S),F(1)/k)
            E=add(E,P)
        for k in range(36):E=mul(E,E)
        v=mul(E,[[0],[0],[1-200*eps],[1]])
        ratio=(sum(u[0]**2 for u in v[:3]).sqrt()-1)/(2*eps)
        check(ratio>140 and (eps>F('1e-7') or abs(ratio+100+8000*d*(b+c))<F('.1')))
        print(eps,'negative eigenvalue / epsilon %.3f'%ratio)
    print('limit %.3f'%(-100-8000*d*(b+c)))
test(5000)
