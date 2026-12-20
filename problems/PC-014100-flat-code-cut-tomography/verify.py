if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as F
from itertools import product,combinations
from math import prod,log,sqrt
S=range(4)
eta=(-1,1,1,1)
def lower(p):return [a*b for a,b in zip(p,eta)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def massive(v):
    s=dot(v,v)
    assert s<1
    return [(1+s)/(1-s)]+[2*t/(1-s)for t in v]
def trans(x,i,v):
    y=x[:]
    c=(1+v*v)/(1-v*v)
    s=2*v/(1-v*v)
    y[0],y[i]=c*x[0]-s*x[i],c*x[i]-s*x[0]
    return y
def tensor(a):return [[a(i,j)for j in S]for i in S]
def trace(T):return sum(eta[i]*T[i][i]for i in S)
def flip(T):
    return tensor(lambda i,j:T[i][j]-(eta[i]*trace(T)/2 if i==j else 0))
def cov(M,i,v):
    B=[trans([F(k==j)for k in S],i,-v)for j in S]
    return tensor(lambda k,l:sum(B[k][a]*B[l][b]*M[a][b]for a,b in product(S,repeat=2)))
def test(p,q):
    a,b=lower(p),lower(q)
    w=[q[i]-p[i] for i in S]
    k=lower(w)
    s=dot(k,w)
    assert s>0 and dot(a,p)==dot(b,q)==-1
    T=tensor(lambda i,j:a[i]*b[j]+a[j]*b[i]-(eta[i]*(dot(a,q)+1)if i==j else 0))
    assert all(dot(w,row)==0 for row in T)
    # 8 pi G = 1
    H=flip(tensor(lambda i,j:2*T[i][j]/s))
    R=tensor(lambda i,j:(s*H[i][j]+k[i]*k[j]*trace(H)-k[i]*dot(w,H[j])-k[j]*dot(w,H[i]))/2)
    assert flip(R)==T
    # Extract spatial part from six oriented plane areas.
    def area(i,j):
        nn=(H[i][i]+H[j][j]+2*H[i][j])/(4 if i==j else 2)
        return (sum(H[a][a]for a in range(1,4))-nn)/2
    ids=(1,2,3)
    tr=sum(area(i,i)for i in ids)
    diag={i:tr-2*area(i,i)for i in ids}
    g={(i,j):diag[i] if i==j else tr-2*area(i,j)-(diag[i]+diag[j])/2
       for i,j in product(ids,repeat=2)}
    assert all(g[i,j]==H[i][j]for i,j in g)
    assert (dot(w[1:],w[1:])*tr-sum(g[i,j]*k[i]*k[j]for i,j in g))/2==T[0][0]
    return H
mom=[massive([F(x,6)for x in v])for v in [(0,0,0),(1,0,-2),(2,-1,0),(-1,2,-3),(2,3,1)]]
total=0
for p,q in combinations(mom,2):
    H=test(p,q)
    for i,v in product(range(1,4),[F(1,5),F(-2,7)]):
        assert test(trans(p,i,v),trans(q,i,v))==cov(H,i,v)
        total+=1
print('mode pairs',10,'boosted constraints and tensors',total)

# Joint weak effects for noncommuting real 2x2 data (a I + b X + c Z).
p=F(1,4)
alpha=F(1,10)
A=[(1,1,0),(0,0,2),(-1,1,1)]
effects=[]
for b in product([0,1],repeat=3):
    prob=prod(p if t else 1-p for t in b)
    M=[prob*(int(i==0)+alpha*sum((x-p)*y[i]for x,y in zip(b,A)))for i in range(3)]
    assert M[0]>0 and M[0]**2>M[1]**2+M[2]**2
    effects.append((b,M))
assert [sum(m[i]for b,m in effects)for i in range(3)]==[1,0,0]
h=lambda x:-x*log(x)-(1-x)*log(1-x)
for j in range(3):
    Q=[sum(m[i]for b,m in effects if b[j])for i in range(3)]
    assert Q==[p*int(i==0)+alpha*p*(1-p)*A[j][i]for i in range(3)]
    x=Q[0]+F(3,5)*Q[1]+F(4,5)*Q[2]
    a,b=0.,.5
    for _ in range(58):
        mid=(a+b)/2
        if h(mid)<h(float(x)):a=mid
        else:b=mid
    assert abs(float(x)-a)<1.e-13
print('joint effects',len(effects),'inverted entropies',len(A))
code=[[0,15],[3,12]]
for i,j,s,t,u in product(range(2),range(2),range(4),range(2),range(2)):
    x=sum((a>>s)&1==t and (b>>s)&1==u and a//(1<<s+1)==b//(1<<s+1) and a%(1<<s)==b%(1<<s)
          for a in code[i] for b in code[j])
    assert x==int(i==j and t==u)
print('erasure matrix elements',64)
