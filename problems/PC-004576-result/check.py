def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from cmath import exp,pi
from random import Random
from collections import defaultdict
rng=Random(4576)
r=range(8)
def mat(f):return [[f(i,j) for j in r] for i in r]
def cay(V):
    a=[[int(i==j)+s*1j*V[i][j] for s in [1,-1] for j in r] for i in r]
    for i in r:
        a[i]=[x/a[i][i] for x in a[i]]
        for j in r:
            if j!=i:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[8:] for row in a]
for name,C,T in [('AIII',0,0),('D',1,0),('C',-1,0),('BDI',1,1),('DIII',1,-1),('CI',-1,1),('CII',-1,-1)]:
    W=mat(lambda i,j:complex(rng.random()-.5,rng.random()-.5))
    V=mat(lambda i,j:W[i][j]+W[j][i].conjugate())
    for bit,s,anti,par in [(1,C,C!=0,-1)]+([(2 if T<0 else 0,T,True,1)] if T else []):
        def tr(i,j):
            x=V[i^bit][j^bit]
            return (-1 if s<0 and (i^j)&bit else 1)*(x.conjugate() if anti else x)
        V=mat(lambda i,j:(V[i][j]+par*tr(i,j))/2)
    M=cay(V)
    d=2 if T<0 else 4
    z=[[(-1)**(i%2)*int(i//(8//d)==k) for k in range(d)] for i in r]
    A=defaultdict(complex)
    for i,j in product(r,repeat=2):
        A[tuple(x+y for x,y in zip(z[i],z[j]))]+=M[i][j]*M[j][i]
    traces=[]
    for theta in product(range(5),repeat=d):
        E=[exp(2j*pi*sum(a*b for a,b in zip(theta,u))/5) for u in z]
        traces.append(sum(M[i][j]*M[j][i]*E[i]*E[j] for i,j in product(r,repeat=2)))
    F=sum(abs(x)**2 for x in A.values())
    check(abs(F-sum(abs(t)**2 for t in traces)/len(traces))<1e-10)
    check(abs(A[(0,)*d]-sum(traces)/len(traces))<1e-10)
    print(name,'raw %.7f connected %.7f'%(F,F-abs(A[(0,)*d])**2))
