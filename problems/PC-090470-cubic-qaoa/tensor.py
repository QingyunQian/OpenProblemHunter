"""Exact spin-history contraction in Gaussian integers. All angles use stereographic parametrization."""
from itertools import product
from functools import lru_cache
from fractions import Fraction
from math import gcd
from enumerate_cones import GROUPS,pp
def angle(a,b):
    d=a*a+b*b
    c=b*b-a*a
    s=2*a*b
    f=gcd(gcd(c,s),d)
    return (c//f,s//f,d//f)
def times(z,w):
    a,b=z; c,d=w
    return (a*c-b*d,a*d+b*c)
def mult(*v):
    a,b=1,0
    for c,d in v:a,b=a*c-b*d,a*d+b*c
    return a,b
def scale(z,k):return z[0]*k,z[1]*k
def dot(v,w):
    a=b=0
    for (c,d),(e,f) in zip(v,w):
        a+=c*e-d*f
        b+=d*e+c*f
    return (a,b)
def mv(A,v):return [dot(a,v) for a in A]
def cross(x,y):
    return [times(a,b) for a,b in zip(x,y)]
spin=list(product((1,-1),repeat=2))
def paths(l,terminal):
    return [s+((t,1),) for s in product(spin,repeat=l) for t in (1,-1)] if terminal else list(product(spin,repeat=l))
leaf=paths(1,True);branch=paths(2,True);root=paths(3,False)
def edge(a,b,angle):
    c,s,d=angle
    z,p=a; t,q=b
    return (d,0) if p==q else (c,s*z*t)
def mix(a,b,angle):
    c,s,d=angle
    z,p=a; t,q=b
    return (d+c*z*t,0) if p==q else (0,s*z*t)
def ze(a,angle):
    c,s,d=angle
    z,p=a
    return (c*z,0) if p==1 else (0,s*z)
def prop(a,angles):
    return mult(*(mix(z,t,ab) for z,t,ab in zip(a,a[1:],angles)))
def link(a,b,angles):
    return mult(*(edge(z,t,ag) for z,t,ag in zip(a,b,angles)))
def kernel(h,g,b):
    weight=[prop(x,b) for x in leaf]
    lmat=[[link(x,a,g) for x in leaf] for a in branch]
    # code 0 for no selected edge, 1,2 for minus odd/even, 3,4 for plus odd/even
    u=[]
    c,s,d=g[0]
    for k in range(5):
        def coef(z,p):
            if k==0:return c*c if p==-1 else d*d
            return (z if k%2 else 1) if p==(-1 if k<=2 else 1) else 0
        u.append(mv(lmat,[scale(w,coef(*x[0])) for x,w in zip(leaf,weight)]))
    bw=[prop(x,b) for x in branch]
    mat=[[link(y,x,g) for y in branch] for x in root]
    vv={(i,j):mv(mat,cross(bw,cross(u[i],u[j]))) for i in range(5) for j in range(i,5)}
    rw=[times(prop(x,b),ze(x[2],b[2])) for x in root]
    rr=[[link(x,y,g) for y in root] for x in root]
    @lru_cache(None)
    def side(x):
        return cross(rw,cross(vv[x[0]],vv[x[1]]))
    @lru_cache(None)
    def action(x):
        return mv(rr,side(x))
    @lru_cache(None)
    def evaluate(a,b):
        y,z=dot(action(a),side(b))
        return y,z
    e,f,k=(t[2] for t in g)
    v,w,x=(t[2] for t in b)
    den=(2*(2*v)*e**3*f)**8*(2*(2*v)*(2*w)*e*f*k)**4*(2*(2*v)*(2*w)*x)**2*e*f*k
    return evaluate,den
def typ(codes):
    a,b,c,d=[tuple(sorted(codes[i:i+2])) for i in (0,2,4,6)]
    return tuple(sorted((tuple(sorted((a,b))),tuple(sorted((c,d))))))
def rules(g):
    c,s,d=g[0]
    return [[(i,j,-1,-1,0,s*s),(i,j,-1,1,1,s*d),(i,j,1,-1,1,s*d)] if GROUPS[x][0]==0 else
            [(a,b,-1,-1,1,-s*s) for a,b in pp[x]] for x,(_,i,j,*_) in enumerate(GROUPS)]
def maker(g,b):
    c,s,d=g[0]
    fun,den=kernel(None,g,b)
    ops=rules(g)
    @lru_cache(None)
    def term(ss):
        signs=[0]*8; par=[0]*8; count=[0]*8
        def add(pos,k,phase):
            if pos==len(ss):
                types=[]
                for i,p in enumerate(signs):
                    if not p:types.append(0);continue
                    types.append((2 if p==-1 else 4)-par[i])
                    if count[i]==1:k*=c if p==-1 else d
                u,v=fun(*typ(types))
                if phase%2:
                    assert u==0
                    val=-v
                else:
                    assert v==0
                    val=u
                return (-k if phase%4>=2 else k)*val
            r=0
            for i,j,p,q,h,mul in ops[ss[pos]]:
                a=signs[i];bb=signs[j]
                if (a and a!=p) or (bb and bb!=q):continue
                signs[i]=p;signs[j]=q
                par[i]^=h;par[j]^=h
                count[i]+=1;count[j]+=1
                r+=add(pos+1,k*mul,phase+(h and GROUPS[ss[pos]][0]==0))
                signs[i]=a;signs[j]=bb
                par[i]^=h;par[j]^=h
                count[i]-=1;count[j]-=1
            return r
        return add(0,1,0)
    from itertools import combinations
    def acc(s):
        return sum(term(a) for i in range(len(s)+1) for a in combinations(s,i))
    def cutnum(s):return den-acc(s)
    return cutnum,2*den
def default():
    import math
    def approx(a):
        r=Fraction(math.tan(a/2)).limit_denominator(5000)
        return angle(r.numerator,r.denominator)
    return [approx(v) for v in (.422,.798,.937)],[approx(2*v) for v in (.609,.459,.235)]
if __name__=='__main__':
    g,b=default()
    print(g,b)
    f,d=maker(g,b)
    print(f(())/d)
    for s in [(),(0,),(16,),(20,),(0,5),(0,2),(40,)]:
        print(s,[GROUPS[i] for i in s],f(s)/d,(f(s)-f(()))/d)
