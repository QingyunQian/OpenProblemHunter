"""Build the subdivided graph and solve first-hitting equations from scratch."""
from small import small,canon
from kernel import *

def hit(E,x):
    es=[]
    n=len(degrees(E))
    for (a,b),l in zip(E,x):
        p=[a]+list(range(n,n+l-1))+[b]
        n+=l-1
        es+=list(zip(p,p[1:]))
    arcs=[e for i,j in es for e in ((i,j),(j,i))]
    assert len(set(arcs))==len(arcs)
    k=len(arcs)
    # For each oriented target solve h_i=1+mean(h_successors) for i!=target.
    T=F(0)
    for f in range(k):
        A=eye(k)
        L=[[1] for _ in arcs];L[f]=[0]
        for u,(a,b) in enumerate(arcs):
            if u==f:continue
            ns=[z for z,(c,d) in enumerate(arcs) if b==c and d!=a]
            for z in ns:A[u][z]-=F(1,len(ns))
        T+=solve(A,L)[0][0]
    return T/k

if __name__=='__main__':
    for r in (2,3,4):
        best,_=small(r,2*r,2*r+8)
        for m,(v,wins) in best.items():
            for _,seqs in sorted(wins):
                E=tuple((a,b) for a,b,t in seqs)
                x=tuple(t for a,b,t in seqs)
                v1=hit(E,x)
                assert v1==v/(2*m)-F(1,2)
                print('rank',r,'m',m,'K',v1)
    # Include kernels with loops and parallel edges together.
    for r in (2,3,4):
        for E in list(cores(r))[::7]:
            x=lower(E);m=sum(x)
            assert hit(E,x)==qval(form(E),x)/(2*m)-F(1,2)
    print('directed-edge first-hitting comparisons passed')
