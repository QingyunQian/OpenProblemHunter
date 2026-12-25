def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from random import Random
def check_example(q):
    s=1+q
    c=1+q+q*q
    f0=2*q/s
    m=(2*s-f0)/c
    M=(2*s*m-1)/c
    a=1-f0*m
    check(m==2/s and M==3/c and a==(1-q)**2/s**2)
    check(M/(m*m-M)==3/a)
    if q==Q(1,20):
        z=(1-q)/s
        n=240
        lo=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
        hi=lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
        def bound(log):return (2*(1-q)*log+2*(1-q)**2/s)/3
        L,U=bound(lo),bound(hi)
        print('q=1/20 floor x 10^10 between',int(L*10**10),int(U*10**10)+1)
        check(U<lo*(1-q))
        check(L>Q(24,10))
for j in range(1,100):check_example(Q(j,100))
def solve(M,b):
    A=[row+[x] for row,x in zip(M,b)]
    for i in range(len(A)):
        A[i]=[v/A[i][i] for v in A[i]]
        for j in range(len(A)):
            if i!=j:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return [v[-1] for v in A]
rng=Random(941)
used=0
for n in range(2,9):
    for rep in range(25):
        R=range(n)
        e=[Q(rng.randrange(1,51)) for i in R]
        h=[Q(rng.randrange(1,51)) for i in R]
        a=[x/sum(h) for x in h]
        L=[[Q(-rng.randrange(1,21)) if i!=j else Q(0) for j in R] for i in R]
        for i in R:L[i][i]=e[i]-sum(L[i])
        u=solve(L,[Q(1)]*n)
        beta=solve([list(t) for t in zip(*L)],a)
        b=[w*x for w,x in zip(beta,e)]
        check(sum(b)==1)
        m=sum(beta)
        M=sum(w*x for w,x in zip(beta,u))
        T=[(x+y)/2 for x,y in zip(a,b)]
        y=sum(w*x for w,x in zip(T,u))
        z=sum((v-w)**2/(4*t) for v,w,t in zip(a,b,T))
        D=I=Q(0)
        for i in R:
            for j in range(i):
                f,g=-beta[i]*L[i][j],-beta[j]*L[j][i]
                D+=(f+g)*(u[i]-u[j])**2/2
                I+=2*(f-g)**2/(f+g)
        check(D==M-sum(v*x*x for v,x in zip(T,u)))
        check(I*D>=4*(m-y)**2 and z*(M-D-y*y)>=(m-y)**2)
        if M<m*m:
            R0=M/(m*m-M)
            check(R0*z>1 and I*(R0*z-1)>=4*z)
            used+=1
check(used>0)
print('175 killed chains checked, active moment bounds',used)
