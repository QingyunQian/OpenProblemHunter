def check(value):
    if not value: raise ArithmeticError("test failed")

from collections import defaultdict
from itertools import product
# Real rotations using skew signed permutation generators on edges of a plaquette.
d=32
edges=[(0,1),(0,2),(2,3),(1,3),(0,1),(3,2)]
def gate(X,e,sign):
    # Differential of a Y rotation on one end conditioned by Z at the other.
    i,j=e
    def col(x):
        m=sign*(-1)**(((x>>i)^(x>>j))&1)
        return ((x,3),(x^(1<<i),4*m))
    R=defaultdict(int)
    for (x,y),a in X.items():
        for u,b in col(x):
            for v,c in col(y):R[u,v]+=a*b*c
    return {k:v for k,v in R.items() if v}
def accum(D,X,r):
    for k,v in X.items():D[k]=D.get(k,0)+r*v
def swap(x):return x^(17 if ((x^(x>>4))&1) else 0)
S={(swap(x),x):1 for x in range(d)}
tot=0
for signs in product([-1,1],repeat=len(edges)):
    paths={1:S}
    direct=S
    for e,s in zip(edges,signs):
        a,b=e
        E=(1<<a)|(1<<b)
        direct=gate(direct,e,s)
        new=defaultdict(dict)
        for k,X in paths.items():
            if k&E==E:
                accum(new[k],gate(X,e,s),1)
            else:
                accum(new[k],X,25)
                if k&E:
                    accum(new[k|E],gate(X,e,s),1)
                    accum(new[k|E],X,-25)
        paths={k:{i:v for i,v in V.items() if v} for k,V in new.items()}
        comb={}
        for k,X in paths.items():
            accum(comb,X,1)
            for i in range(4):
                if k>>i&1:continue
                for (x,y),v in X.items():
                    check(((x^y)>>i)&1==0 and X[x^(1<<i),y^(1<<i)]==v)
        check(direct=={k:v for k,v in comb.items() if v})
        tot+=1
    check(sum(v*v for v in direct.values())==d*25**(2*len(edges)))
print('exact swap expansions verified at',tot,'prefixes')
# Verify the growth-history counting bound even with overlapping schedules.
for sign in [1,-1]:
    step=edges[::sign]*3
    C={1:1}
    for a,b in step:
        E=1<<a|1<<b
        new=defaultdict(int,C)
        for k,v in C.items():
            if k&E and k&E!=E:new[k|E]+=v
        C=new
    for k,v in C.items():
        internal=sum(k&((1<<a)|(1<<b))==((1<<a)|(1<<b)) for a,b in step)
        from math import comb
        check(v<=comb(internal,k.bit_count()-1))
    print('support counts',sorted(C.items()))
