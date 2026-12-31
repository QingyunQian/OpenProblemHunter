"""Independent angular Galerkin computation. Numerical diagnostics, not a proof."""
from decimal import Decimal as D, getcontext
getcontext().prec=44
N=8
ZERO=D(0)
ONE=D(1)


def eye(n):
    return [[D(i==j) for j in range(n)] for i in range(n)]


def mul(A,B):
    col=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,c)) for c in col] for row in A]


def add(A,B,fac=ONE):
    return [[x+fac*y for x,y in zip(a,b)] for a,b in zip(A,B)]


def solve(A,B):
    w=[x+y for x,y in zip(A,B)]
    n=len(A)
    for j in range(n):
        k=max(range(j,n),key=lambda i: abs(w[i][j]))
        w[k],w[j]=w[j],w[k]
        d=w[j][j]
        w[j]=[x/d for x in w[j]]
        for i in range(n):
            if i!=j:
                d=w[i][j]
                w[i]=[x-d*y for x,y in zip(w[i],w[j])]
    return [r[n:] for r in w]


def calc(f,a,t,q):
    # State = Fourier coefficients of h, then h_x/t, where t=sqrt(nu).
    j=t.bit_length()+6
    H=D(t)/2**j
    B=[[ZERO]*(2*N) for _ in range(2*N)]
    for i in range(N):
        B[i][i+N]=H
        B[N+i][i]=H*(i*i+q/t**2)
        B[N+i][N+i]=-H*f/t
        if i:
            B[N+i-1][N+i]=H*a/2
        if i+1<N:
            B[N+i+1][N+i]=H*a/(2 if i else 1)
    # Taylor series for exact transfer over one tiny subinterval.
    L=eye(2*N)
    R=eye(2*N)
    Z=eye(2*N)
    for k in range(1,42):
        Z=[[x/k for x in r] for r in mul(B,Z)]
        R=add(R,Z)
        L=add(L,Z,(-1)**k)
    M=solve(L[:N]+R[:N],eye(2*N))[:N]
    for _ in range(j):
        L,R=[r[:N] for r in M],[r[N:] for r in M]
        A=add(eye(N),add(mul(L,R),mul(R,L)),-1)
        M=solve(A,[x+y for x,y in zip(mul(L,L),mul(R,R))])
    return (M[0][N]/M[0][0]).ln()


def asymptote(f,a):
    r=a*a/2
    d=1+r
    x=f/(2*d)
    sh=(x.exp()-(-x).exp())/2
    ch=(x.exp()+(-x).exp())/2
    ap=(ch/sh-x/sh**2)/(2*x)
    return f*r/d**2*(ap+7*r/(4*d)*(1-ap))


if __name__=="__main__":
    q=D('1e-10')
    for F,A in [(1,'0.5'),(2,'2'),(6,'5')]:
        f,a=D(F),D(A)
        lead=asymptote(f,a)
        print("f",f,"a",a,"predicted scaled limit",round(lead,10))
        errs=[]
        for t in (64,256,1024):
            num=(calc(f,a,t,q)-calc(f,a,t,-q))*t*t/(2*q)
            err=abs(num/lead-1)
            errs.append(err)
            print("  nu",t*t,"scaled value",round(num,10),"relative error",round(err,8))
        assert errs[0]>errs[1]>errs[2] and errs[-1]<D('.02')
