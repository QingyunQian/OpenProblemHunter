"""Exact checks for the two protocols. Entries are real rational numbers."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

bits=list(product(range(2),repeat=2))
def require(test):
    if not test:
        raise ArithmeticError("failed equality")

def free(m,x,y):
    # Omit 1/sqrt(m) from each ket and divide at contraction.
    out={}
    for j in range(1,m+1):
        for a in range(4**j):
            def leg(z):
                return (a%4,j-1,a//4) if z else (0,j,a)
            i,u,v=leg(x)
            k,w,t=leg(y)
            out[i,k,(u,v,w,t)]=F(1,2**j)
    return out

def paid(x,y):
    out=defaultdict(F)
    for l,p in bits:
        # Local pairing labels after exchange PQ, RL.
        a,b,c,d=(l,p,l,p) if x else (p,p,l,l)
        # Bell decoder CNOT then H on first bit. Include a common
        # sqrt(2) multiplier per zero control outside the loop.
        for i,j in bits:
            if (x and i!=a) or (y and j!=c): continue
            sign=(-1)**((1-x)*i*a+(1-y)*j*c)
            A=2*i+(b if x else b^a)
            B=2*j+(d if y else d^c)
            out[A*x,B*y,((1-x)*A,(1-y)*B)]+=F(sign,2)
    return {k:v for k,v in out.items() if v}

def check_kets(kets,m,alpha,paid_mode):
    for x,y in bits:
        for X,Y in bits:
            if x-y!=X-Y: continue # average opposite cube-root phases
            rho=defaultdict(F)
            scale=m if not paid_mode else 2**((4-x-y-X-Y)//2)
            for (a,b,e),v in kets[x,y].items():
                for (c,d,f),u in kets[X,Y].items():
                    if e!=f: continue
                    # Joint shift, average opposite fourth-root phases
                    if (x*a-y*b-X*c+Y*d)%4: continue
                    for r in range(4):
                        rho[(a+x*r)%4,(b+y*r)%4,(c+X*r)%4,(d+Y*r)%4]+=v*u/(4*scale)
            target={}
            if x!=y:
                for a in range(4):
                    target[x*a,y*a,x*a,y*a]=F(1,4)
            else:
                for a in range(4**x):
                    for c in range(4**X):
                        target[a,a,c,c]=(F(1) if x==X else alpha)/2**(x+X)
            require({k:v for k,v in rho.items() if v}=={k:v for k,v in target.items() if v})

def main():
    check_kets({k:paid(*k) for k in bits},1,F(1),True)
    for x in range(2):
        actual=set()
        for l,p in bits:
            P,Q,R,L=(l,p,l,p) if x else (p,p,l,l)
            if x: R,Q=Q,R
            actual.add((P,Q,R,L))
        require(actual=={(p,p,l,l) for p,l in bits})
    print("one ebit: matched coherence, mismatches and inactive recovery passed")
    for m in range(1,5):
        check_kets({k:free(m,*k) for k in bits},m,F(m-1,m),False)
        print("free protocol, level count",m,"coherence",F(m-1,m),"passed")

if __name__=="__main__":
    main()
