"""Exact finite recursions for the survival proof. Standard library."""
from fractions import Fraction as Q
from itertools import product

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def matvec(G,f):
    return [dot(row,f) for row in G]

def test(v,G,lam,r,T,cut):
    """Two potential children, each with chance 1/(2r) of attempting a G-step."""
    assert all(sum(row)<=1 for row in G)
    assert G==[list(row) for row in zip(*G)]
    assert matvec(G,v)==[lam*x for x in v]
    B=Q(sum(v)); D=Q(dot(v,v))
    mask=[int(x<=cut) for x in v]
    delta=1-dot(v,[x*y for x,y in zip(v,mask)])/D
    mu=[x/B for x in v]
    first=[a*x for a,x in zip(mask,v)]
    second=[a*x*x for a,x in zip(mask,v)]
    surv=list(mask)
    pop=[Q(1)]*len(v)
    rho=lam/r
    for t in range(T+1):
        assert dot(mu,pop)==rho**t
        assert dot(mu,first)>=rho**t*(1-(t+1)*delta)*D/B
        assert dot(mu,second)<=(1+t)*cut*D/B
        assert dot(mu,first)**2<=dot(mu,surv)*dot(mu,second)
        f=matvec(G,first)
        b=matvec(G,second)
        p=matvec(G,surv)
        first=[a*x/r for a,x in zip(mask,f)]
        second=[a*(y/r+x*x/(2*r*r)) for a,x,y in zip(mask,f,b)]
        surv=[a*(x/r-x*x/(4*r*r)) for a,x in zip(mask,p)]
        pop=[x/r for x in matvec(G,pop)]

if __name__=="__main__":
    # A symmetric PSD substochastic kernel with a prescribed nonuniform Perron vector.
    count=0
    for v in ([1,1,1,0],[1,2,3,0],[1,3,8,1],[15,4,1,2]):
        lam=Q(3,5)
        G=[[Q(int(i==j),2)+Q(v[i]*v[j],10*dot(v,v))
            for j in range(4)] for i in range(4)]
        for r,cut in product([lam,Q(5,8),Q(13,20)],sorted(set(v))):
            test(v,G,lam,r,12,cut)
            count+=1
    # Rare spike. Smooth shape bounded, unsmoothed third moment exponential.
    for m in range(4,31):
        N=2**(6*m)
        ratio=2**(2*m)
        M=2**(5*m)
        S=M+ratio**2
        assert M+1<N
        assert Q(ratio**2,S)<Q(1,2**m)
        assert Q(M+ratio,S)<=1
        assert Q((M+ratio)*(M+ratio**3),S*S)>=Q(2**m,4)
    print("PASS",count,"exact branching recursions through T=12 and 27 sparse spike examples")
