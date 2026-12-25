def check(value):
    if not value: raise ArithmeticError("test failed")

from math import isqrt, factorial
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
getcontext().prec=62
B=10**36
S=B*B

def root(x):
    return isqrt(x.numerator*S//x.denominator)

def normupper(a,t):
    x=a*a*(1+t)
    check(0<=x<=60)
    z=F(1)
    for n in range(360,0,-1):
        z=1+x*z/n
    return (z+F(1,10**80))*B/root(1-t*t)

def weights(N):
    p=sum(F((-1)**j,factorial(j)) for j in range(66))
    check(factorial(66)>100*S)
    eta=int(S/(1+p))
    P=[S]
    L,A=[],[]
    for i in range(N):
        L.append([isqrt(v) for v in P])
        A.append([isqrt(v*eta//S) for v in P])
        P=[(eta*x+(S-eta)*y)//S for x,y in zip(P+[0],[0]+P)]
    return L,A

def blocks(a,t,N,M):
    check(2<=N<=500 and 2<=M<=500)
    s=a*(1+t)
    v=[F(1),s]
    for n in range(1,N-1):
        v.append(s*v[-1]-n*t*v[-2])
    h=[x*x/factorial(i) for i,x in enumerate(v)]
    C=[sum(h[k::3]) for k in range(3)]
    Z=normupper(a,t) if N>2 else sum(C)
    if N==2: check(a==1 and t==0)
    tail=Z-sum(C)
    check(0<=tail and Z<10*min(C[:2]))
    eps=root(tail/min(C[:2]))+1
    c=[(1 if x>=0 else -1)*root(h[i]/(2*C[i%3])) if i%3!=2 else 0 for i,x in enumerate(v)]
    L,A=weights(max(N,M))
    # Group attenuated reference-mode entries by the difference of residues
    R=[[[0]*M for j in range(M)] for s in range(3)]
    for g in range(3):
        U=[[c[i+l]*L[i+l][l]//B for l in range((-g)%3,N-i,3)] for i in range(N)]
        for i in range(min(N,M)):
            if (i-g)%3==2: continue
            for j in range(i,min(N,M)):
                if (j-g)%3==2: continue
                r=sum(x*y for x,y in zip(U[i],U[j]))//B
                R[g][i][j]=R[g][j][i]=r
    J=[]
    for g in range(3):
        ids=[i for i in range(M) if (i-g)%3<2]
        W=[[0]*len(ids) for i in ids]
        for x,i in enumerate(ids):
            for y in range(x,len(ids)):
                j=ids[y]
                w=sum(A[i][b]*A[j][b]*R[(g-b)%3][i-b][j-b] for b in range(i+1))//S
                W[x][y]=W[y][x]=w
        J.append((ids,W))
    tr=sum(W[i][i] for ids,W in J for i in range(len(W)))
    check(tr>B//2)
    eps+=isqrt(max(0,B-tr+10**11)*B)+1
    K=[[[0]*len(range(g,M,3)) for j in range(g,M,3)] for g in range(3)]
    for ids,W in J:
        for x,i in enumerate(ids):
            for y,j in enumerate(ids):
                if i%3==j%3:
                    K[i%3][i//3][j//3]+=W[x][y]
    return eps,[W for ids,W in J],K

def values(H):
    n=len(H)
    check(n<=500)
    for j in range(n-2):
        a=j+1
        for b in range(a+1,n):
            x,y=H[a][j],H[b][j]
            if not y: continue
            r=isqrt((x*x+y*y)*S)
            c,d=x*S//r,y*S//r
            X,Y=H[a],H[b]
            for k in range(j,n):
                u,v=X[k],Y[k]
                X[k],Y[k]=(c*u+d*v)//B,(-d*u+c*v)//B
            for k in (a,b):
                u,v=H[k][a],H[k][b]
                H[k][a],H[k][b]=(c*u+d*v)//B,(-d*u+c*v)//B
            Y[j]=0
            for k in range(j,n):
                H[k][a]=X[k]
                H[k][b]=Y[k]
            Y[a]=X[b]
    diag=[H[i][i] for i in range(n)]
    off=[H[i][i-1]**2 for i in range(1,n)]
    def count(x):
        p=(diag[0]-x) or 1
        m=int(p<0)
        for i,b in enumerate(off,1):
            p=(diag[i]-x-b//p) or 1
            m+=p<0
        return m
    def split(lo,hi,i,j):
        if i==j: return []
        if hi-lo<=10**10: return [max(lo,0)]*(j-i)
        mid=(lo+hi)//2
        k=min(j,max(i,count(mid)))
        return split(lo,mid,i,k)+split(mid,hi,k,j)
    return split(0,2*B,0,n)

def entropy(blocks):
    v=[x for H in blocks for x in values(H) if x]
    total=sum(v)
    check(total>B//2)
    return sum((D(x)/total)*(D(total)/x).ln() for x in v)/D(2).ln()

def certify(a,t,N,M,low,high,radius):
    eps,J,K=blocks(a,t,N,M)
    info=entropy(K)-entropy(J)
    delta=D(eps)/B+30*D(radius)
    check(0<delta<D('0.01'))
    margin=delta*(2+((1+delta)/delta).ln()/D(2).ln()+2)+D('1e-14')
    print(a,t,N,M,radius,'bits',format(info,'.11e'),'error <=',format(margin*D('1.001'),'.4e'),flush=True)
    check(D(low)<info-margin and info+margin<D(high))

certify(F(1),F(0),2,68,'-0.04549','-0.04548','0')
certify(F(17,4),F(0),105,130,'-1.2e-8','-9e-9','1e-12')
certify(F(17,4),F(-3,4),280,280,'3.9e-4','4.3e-4','1e-8')
certify(F(17,4),F(21,25),320,320,'1.5e-6','1.8e-6','1e-10')
