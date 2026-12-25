def check(value):
    if not value: raise ArithmeticError("test failed")

def pulses(s):
    h=[s]
    for r in range(12):
        s=''.join(str(1-int(c))if k%2==1-r%2 and s[k-1]==s[(k+1)%6]=='0' else c for k,c in enumerate(s))
        h.append(s)
    return h
z=pulses("001001")
check(z[:6]==['001001','001000','100010','100010','001000','001001'])
check(all(z[i+5]==s[3:]+s[:3] for i,s in enumerate(z[:8])))
check([i for i,s in enumerate(pulses("010101")[:7]) if s=="010101"]==[0,5,6])
from fractions import Fraction as Q
from math import factorial
def moments(n,D):
    mask=(1<<n)-1
    A=mask//7*4
    S=[0]
    for j in range(n):
        S += [x+2**j for x in S if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ind={}
    reps=[]
    for x in S:
        if x in ind:continue
        k=len(reps)
        reps.append(x)
        for h in range(0,n,3):ind[((x<<h)&mask)|(x>>(n-h))]=k
    N=[[ind[x^(1<<j)] for j in range(n) if (x^(1<<j)) in ind] for x in reps]
    v=[int(x==A) for x in reps]
    out=[]
    from collections import Counter
    weights=Counter(ind.values())
    out=[0]*(D+1)
    for l in range(D//2+1):
        out[2*l]=(-1)**l*sum(weights[i]*x*x for i,x in enumerate(v) if x)
        v=[sum(v[j] for j in row) if (l+1+n//3-reps[i].bit_count())%2==0 else 0 for i,row in enumerate(N)]
    return out

def bracket(n):
    D=340
    z=moments(n,D)
    lo,hi=Q(7,2),Q(18,5)
    def val(t,j):
        a=0
        for l in range(D,j-1,-1):
            a=z[l]+a*t/(l-j+1)
        return a
    for j in range(3):
        check(n**j*(hi*n)**(D+1-j)/factorial(D+1-j)<Q(1,10**20))
    mid=(lo+hi)/2
    sign=1 if val(mid,0)>0 else -1
    def g(t,j):return sign*val(t,j)
    # Control curvature variation by the absolute third spectral moment
    M=Q(n,3)
    M4=z[4]
    print('bounds',n,sign,float(g(mid,0)),float(g(lo,1)),float(g(hi,1)),float(g(mid,2)),float(M*M4)**.5/20)
    e=Q(1,10**20)
    check(-z[2]==M and sign==1)
    check(g(mid,0)>e and (g(mid,0)-e)**2>M/400)
    check(g(mid,2)<-e and (g(mid,2)+e)**2>M*M4/400)
    check(g(lo,1)>e and g(hi,1)<-e)
    for _ in range(13):
        a=(lo+hi)/2
        check(abs(g(a,1))>e)
        if g(a,1)>0:lo=a
        else:hi=a
    print(n,float(lo),float(hi),float(g(lo,0)**2))
for n in [12,18,24]:bracket(n)
from math import sin,cos,pi
def chain(n):
    states=[0]
    for j in range(n):
        states += [x+(1<<j) for x in states if not ((x<<1)&(1<<j)) and (j!=n-1 or not x&1)]
    ids={v:i for i,v in enumerate(states)}
    moves=[[(i,ids[x|1<<j])for i,x in enumerate(states) if not x>>j&1 and x|1<<j in ids] for j in range(n)]
    at=ids[sum(1<<j for j in range(2,n,3))]
    def F(t,m):
        c,s=cos(2*t/m),sin(2*t/m)
        a=[0.]*len(ids)
        a[at]=1.
        for u in range(m):
            for j in range(1-u%2,n,2):
                for x,y in moves[j]:
                    a[x],a[y]=c*a[x]-s*a[y],s*a[x]+c*a[y]
        return a[at]**2
    return F
for n in (18,):
    F=chain(n)
    for m in (5,6,7,8,9,19,48):
        ts=[3.20+i*.04 for i in range(21) if 3.2+i*.04<=m*pi/4]
        v,t=max((F(t,m),t) for t in ts)
        print(n,m,round(t,3),round(v,6))
