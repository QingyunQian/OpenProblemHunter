"""Exact universal certificates. No optimizer or external data required."""
from functools import lru_cache
from fractions import Fraction as F
from math import comb, lcm
from collections import Counter
C=lru_cache(None)(comb)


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

def denominator(Y,q,m,t):
    ans=Y[0]
    T=min(6*q,5*q+3*t+1)
    for j in range(1,min(q,(len(Y)-1)//6)+1):
        b=C(q,j)
        v=odd_counts(q,j)
        u=T//m
        beta=max(0,v[u+1]-v[u]) if u<q else 0
        total=min(j*b*T//q,beta*T+m*max(t-beta*i for i,t in enumerate(v)))
        z=total//b
        assert 0<=z<=6*j
        slope=max([0]+[(Y[z]-Y[t])//(t-z) for t in range(z+1,6*j+1)])
        intercept=min(Y[t]+slope*t for t in range(1,6*j+1))
        ans+=max(0,b*intercept-slope*total)
    return ans


GOALS={144:F(968,9),288:F(51984,143),512:F(8381,8)}

def prove(N,G):
    counts=Counter()
    for m in range(1,N+1):
        for d in range(7,m+1):
            t=(d-2)//2
            k=max(1,2*(m+t)-N,(2*(m+t)*G.numerator)//(G.denominator*d*d+G.numerator)+1)
            if k>m-d+1:
                continue
            counts['cases']+=1
            if k>cap_ball(m,d):
                counts['ball']+=1
                continue
            M=m+d%2
            D=d+d%2
            top,f,_=polynomial(M,D)
            if top<f(0)<<k:
                counts['origin']+=1
                continue
            Y=[f(i) for i in range(min(M,60)+1)]
            bot=denominator(Y,m-k,m,t)
            if top>=bot<<k:
                raise ArithmeticError((N,m,k,d))
            counts['sparse']+=1
    assert counts['cases']==sum(counts[t] for t in ['ball','origin','sparse'])
    print(N,G,dict(sorted(counts.items())),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("enable assertions")
    for N,G in GOALS.items():
        prove(N,G)
