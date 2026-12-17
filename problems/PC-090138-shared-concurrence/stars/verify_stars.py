"""PC-90138. Exact five- and six-qubit tests, Python 3.10+, no dependencies."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

def rho2(ket,i,j):
    assert i!=j
    M=[[F(0) for _ in range(4)] for _ in range(4)]
    for x,u in ket.items():
        for y,v in ket.items():
            if all(x[k]==y[k] for k in range(len(x)) if k not in (i,j)):
                M[2*x[i]+x[j]][2*y[i]+y[j]]+=u*v
    assert sum(M[t][t] for t in range(4))==1
    return M

def x_test(M):
    assert all(not M[i][j] for i,j in product(range(4),repeat=2)
               if i!=j and i+j!=3)
    return (M[0][3]**2-M[1][1]*M[2][2],M[1][2]**2-M[0][0]*M[3][3])

def exact(k):
    c,s=F(24,25),F(7,25)
    p,q=F(1,10),F(9,10)
    G={ (0,0):{(0,0):c,(1,1):s}, (1,1):{(0,0):-s,(1,1):c},
        (0,1):{(0,1):F(1)}, (1,0):{(1,0):F(1)} }
    double=[((1,0),F(3,5)),((0,1),F(4,5))]
    def encoded(n,x):
        if x==0:return [((0,)*n,F(1))]
        return [((1,),F(1))] if n==1 else double
    ket=defaultdict(F)
    for (x,y),rot in G.items():
        amp=[q,F(3,10),p][x+y]
        for (a,b),u in rot.items():
            for v,r in encoded(2,x):
                for w,t in encoded(k,y):
                    ket[(a,b)+v+w]+=amp*u*r*t
    M=rho2(ket,0,1)
    assert sum(v*v for row in M for v in row)==F(1681,2500)
    assert x_test(M)[0]==(c*s*(q-p))**2-(p*q)**2>0
    print('2 x',2+k,'A purity 1681/2500, partial transpose minor',-x_test(M)[0])
    for i in range(2):
        for j in range(2,4+k):
            R=rho2(ket,i,j)
            f,g=x_test(R)
            match=(i==0)==(j<4)
            assert (f>0)==match and g<0
            if match:
                lam=(F(9,25),F(16,25))[j%2] if j<4 or k==2 else F(1)
                b=p*p*s*s;a=q*q*s*s
                assert R[0][3]>0 and R[0][3]**2==lam*c*c*p*q
                assert R[1][1]==lam*b and R[2][2]==a+(1-lam)*(p-b)
            print('A%d B%d'%(i+1,j-1), 'positive' if max(f,g)>0 else 'zero',f,g)
if __name__=='__main__':
    assert __debug__
    exact(1)
    exact(2)
