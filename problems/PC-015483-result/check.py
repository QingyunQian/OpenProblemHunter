def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
class Z:
    def __init__(self,r,i=0):
        self.real,self.imag=F(r),F(i)
    def __neg__(self):return Z(-self.real,-self.imag)
    def __add__(self,v):return Z(self.real+v.real,self.imag+v.imag)
    __radd__=__add__
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):return Z(self.real*v.real-self.imag*v.imag,self.real*v.imag+self.imag*v.real)
    __rmul__=__mul__
    def conjugate(self):return Z(self.real,-self.imag)
    def __bool__(self):return bool(self.real or self.imag)
def phase(t):
    return Z((1-t*t)/(1+t*t),2*t/(1+t*t))
from itertools import product
def loss(c,s,a,b,d,e,defect):
    # vertex labels in a breadth first list, with roots 0 and 1
    P=list(product(range(2),repeat=4))
    def edge(p,q):
        x,X,y,Y=p
        r,R,t,T=q
        u=a if x!=r else 1
        v=a.conjugate() if X!=R else 1
        w=d if y!=t else 1
        z=d.conjugate() if Y!=T else 1
        return u*v*w*z
    W=[[edge(p,q) for q in P] for p in P]
    def weights(j):
        h=[s,c] if j in defect else [c,s]
        def mix(z,y,x):return z*(x==y)+(1-z)*h[y]*h[x]
        out=[]
        for x,X,y,Y in P:
            if j>=6:wt=h[x]**2*(x==X)*(y==Y==0) # layer one phase only
            else:
                obs=(sum((1-2*r)*mix(e,r,y)*mix(e,r,Y).conjugate() for r in (0,1)) if j<2 else (y==Y))
                wt=h[x]*h[X]*mix(b,y,x)*mix(b,Y,X).conjugate()*obs
            out.append(wt)
        return out
    def subtree(j):
        u=weights(j)
        if j<6:
            for k in [2*j+2,2*j+3]:
                v=subtree(k)
                for l in range(16):u[l]*=sum(W[l][m]*v[m] for m in range(16) if v[m])
        return u
    u,v=subtree(0),subtree(1)
    val=sum(u[l]*W[l][m]*v[m] for l in range(16) for m in range(16))
    check(val.imag==0)
    return (1-val.real)/2

def score(c,s,a,b,d,e):
    def f(*ts):return loss(c,s,a,b,d,e,set(ts))
    base=f()
    # an uncut seed edge gives a sign reversal on that branch only
    def excess(k):
        total=0
        for bad in [0,1]:
            num=k if bad else 3-k
            if num==0:continue
            peers=k-bad
            first=([1,4,5,10,11,12,13] if bad else [])+([2,6,7,3,8,9][:3*peers])
            second=([0,1,3,4,5,8,9,10,11,12,13] if bad else [])+([6,7][:peers])
            third=[6] if bad else []
            total+=num*(f(*first)+2*f(*second)+4*f(*third)-7*base)
        return total
    z=[excess(i) for i in range(4)]
    return base,z,(z[0]+z[3])/3+190*base,(z[1]+z[2])/3+190*base
p=phase(F(1,150))
params=[phase(F(t,1000)) for t in (654,-923,-245,-7350)]
base,vals,x,y=score(p.real,p.imag,*params)
print("baseline x 10^9 floor",base*10**9//1)
print("excess x 10^9 floors",[v*10**9//1 for v in vals])
print("loss factors at min density x 10^9 floors",x*10**9//1,y*10**9//1)
check(0<base and vals[0]==0 and x<F(999,1000) and y<F(9999,10000))
check(score(F(1),F(0),*params)==(0,[0,1,2,3],1,1))
