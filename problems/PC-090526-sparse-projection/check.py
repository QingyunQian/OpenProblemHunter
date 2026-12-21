"""Exact universal certificates. No optimizer or external data required."""
from functools import lru_cache
from fractions import Fraction as F
from math import comb, lcm
from collections import Counter
C=lru_cache(None)(comb)
GOALS={144:F(845,6),288:F(4232,9),512:F(21853,16)}

def cap_ball(m,d):
    # Exclude by Singleton and the proposal's translated-ball inequality.
    v=b=1
    u=m-d+1
    for w in range(1,m//2+1):
        delta=m*d-2*w*(m-w)
        if delta<=0:break
        b=b*(m-w+1)//w
        v+=b
        u=min(u,((m*d<<m)//(delta*v)).bit_length()-1)
    return u

def polynomial(M,D):
    # Radial integer Fourier weights for a sign polynomial.
    y=M-2*D
    K=[1]
    for i in range(M):
        t=y*K[-1]-((M+1-i)*K[-2] if i else 0)
        assert t%(i+1)==0
        if t<=0:break
        K.append(t//(i+1))
    e=len(K)-1
    L=lcm(*(C(M,j) for j in range(e+1)))
    h=[x*(L//C(M,j)) for j,x in enumerate(K)]
    def at(i):return h[i] if 0<=i<=e else 0
    def residual(i):
        return i*at(i-1)+(M-i)*at(i+1)-y*at(i)
    assert e<M and all(residual(i)==0 for i in range(e))
    A,B=residual(e),residual(e+1)
    assert A>=0 and B>=0
    top=2*D*(L*sum(K))**2
    def shell(j,p):
        return sum(C(j,u)*C(M-j,p-u)*at(j+p-2*u)
                   for u in range(min(p,j)+1))
    def coeff(j):return A*shell(j,e)+B*shell(j,e+1)
    return top,coeff,h

@lru_cache(4096)
def odd_counts(q,j):
    # For each column weight c, count j-subsets with odd intersection.
    return tuple(sum(C(c,l)*C(q-c,j-l) for l in range(1,j+1,2))
                 for c in range(q+1))

def denominator(Y,q,m):
    ans=Y[0]
    T=min(5*q,(25*q+2*m)//7)
    for j in range(1,min(q,(len(Y)-1)//6)+1):
        b=C(q,j)
        v=odd_counts(q,j)
        u=T//m
        beta=max(0,v[u+1]-v[u]) if u<q else 0
        total=min(j*b*T//q,beta*T+m*max(t-beta*i for i,t in enumerate(v)))
        z=total//b
        assert 0<=z<=5*j
        slope=max(0,max((Y[z]-Y[t])//(t-z) for t in range(z+1,6*j+1)))
        intercept=min(Y[t]+slope*t for t in range(1,6*j+1))
        ans+=max(0,b*intercept-slope*total)
    return ans

def prove(N,G):
    hist=Counter()
    # Need only triples strictly above G. Distances 1 and 2 give at most 4.
    for m in range(1,N+1):
        for d in range(3,min(m,N-m+1)+1):
            lo=max(1,2*m-N,(2*m*G.numerator)//(G.denominator*d*d+G.numerator)+1)
            hi=m-d+1
            if lo>hi:continue
            hist["above"]+=hi-lo+1
            z=cap_ball(m,d)
            hist["ball"]+=hi-max(lo-1,z)
            hi=z
            if hi<lo:continue
            M=m+d%2
            D=d+d%2
            top,f,_=polynomial(M,D)
            if f(0):
                z=min(hi,(top//f(0)).bit_length()-1)
                hist["base"]+=hi-max(lo-1,z)
                hi=z
            if hi<lo:continue
            Y=[f(i) for i in range(min(M,60)+1)]
            for k in range(lo,hi+1):
                bot=denominator(Y,m-k,m)
                if top>=bot<<k:raise AssertionError((N,m,d,k,top,bot))
                hist["dual"]+=1
    assert hist["above"]==sum(hist[t] for t in ["base","dual","ball"])
    print(N,str(G),dict(sorted(hist.items())),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit("Run with assertions enabled.")
    for N,G in GOALS.items():prove(N,G)
