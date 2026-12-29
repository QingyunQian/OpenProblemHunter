"""Exact homogeneous port-inequality certificate. Standard library only."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb


DEN = 10**18
LOW = 1839286755214161132


def cubic(num):
    return num**3 - DEN*num**2 - DEN**2*num - DEN**3


assert cubic(LOW) < 0 < cubic(LOW+1)


class Ring(tuple):
    """Integer triples a+b*r+c*r^2 in the real embedding r>1."""

    def __new__(cls, a=0, b=0, c=0):
        return tuple.__new__(cls,(a,b,c))

    def __add__(self, other):
        if isinstance(other,int):
            other=Ring(other)
        return Ring(self[0]+other[0],self[1]+other[1],self[2]+other[2])

    __radd__ = __add__

    def __neg__(self):
        return Ring(-self[0],-self[1],-self[2])

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        x,y,z=self
        if isinstance(other,int):
            return Ring(x*other,y*other,z*other)
        a,b,c=other
        d=y*c+z*b
        e=z*c
        # r^3 = 1+r+r^2, r^4 = 1+2r+2r^2.
        return Ring(x*a+d+e,x*b+y*a+d+2*e,x*c+y*b+z*a+d+2*e)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n>=0
        ans=Ring(1)
        for _ in range(n):
            ans=ans*self
        return ans

    def sign(self):
        x,y,z=self
        if not (x or y or z):
            return 0
        lo=x*DEN*DEN+y*DEN*(LOW+(y<0))+z*(LOW+(z<0))**2
        hi=x*DEN*DEN+y*DEN*(LOW+(y>0))+z*(LOW+(z>0))**2
        if lo>0:
            return 1
        if hi<0:
            return -1
        raise ArithmeticError("inconclusive interval")


r=Ring(0,1,0)
ri=r*r-r-1
assert r*ri==Ring(1)
v=(r*r,r,Ring(1))
u=(*v,r*r+r)


def parts(n,m):
    if m==1:
        yield (n,)
    else:
        for i in range(n+1):
            for s in parts(n-i,m-1):
                yield (i,)+s


def polynomial(p,values,base):
    # Store the potential polynomial multiplied by p*base.
    terms={j:Ring(p*b) for j,b in zip(parts(p,3),values,strict=True) if max(j)<p}
    for i,t in enumerate((Ring(1),r-1,ri)):
        total=sum((c*j[i]*r**(2*j[0]+j[1]) for j,c in terms.items()),Ring())
        assert all(x%p==0 for x in total)
        target=p*base*(r+1)**(p-1)*t*v[i]
        terms[tuple(p*int(i==k) for k in range(3))]=(target-Ring(*(x//p for x in total)))*ri**(p*(2-i))
    assert all(c.sign()>0 for c in terms.values())
    for i,t in enumerate((Ring(1),r-1,ri)):
        total=sum((c*j[i]*r**(2*j[0]+j[1]) for j,c in terms.items()),Ring())
        assert total == p*p*base*(r+1)**(p-1)*t*v[i]
    return terms


def difference(p,V,base,a):
    f={k:Ring() for k in parts(p,4)}
    for j,c in V.items():
        f[j+(0,)]+=c*r**p
        order=[(2,0,1),(0,2,1),(0,1,2)][a]
        l=tuple(j[order.index(i)] for i in range(3))
        for t in range(l[2]+1):
            f[l[:2]+(l[2]-t,t)]-=c*comb(l[2],t)
    f[(0,0,0,p)]+=p*base
    for t in range(p+1):
        f[(t,p-t,0,0)]-=p*base*comb(p,t)
    return f


def twist(f,i,j):
    # In the polynomial f substitute t_i -> t_i + t_j.
    g=f.copy()
    for k,c in f.items():
        for m in range(1,k[i]+1):
            t=list(k)
            t[i]-=m
            t[j]+=m
            g[tuple(t)]+=c*comb(k[i],m)
    return g


def chart(f,perm):
    # q_i/u_i are successive partial sums in the order perm.
    g={}
    for k,c in f.items():
        val=c
        for i,t in enumerate(k):
            val=val*u[i]**t
        g[k]=val
    for i in range(3,0,-1):
        g=twist(g,perm[i],perm[i-1])
    return g


def midpoint(f,i,j):
    # After twisting, replace t_j by t_j/2 and clear 2^p.
    return {k:c*(2**(sum(k)-k[j])) for k,c in twist(f,i,j).items()}


def recurse(f,stats,d,rays,critical):
    bad=[k for k,c in f.items() if c.sign()<0]
    stats["nodes"]+=1
    stats["depth"]=max(stats["depth"],d)
    if not bad:
        return True
    if d>=60 or stats["nodes"]>12000:
        return False
    # Choose a subdivision using only rational scores. The score does
    # not enter any inference; both daughter cones must be checked.
    priority=[k for k in bad if critical>=0 and k[critical]>=sum(k)-2]
    choices={}
    for k in priority or bad:
        supp=[i for i,t in enumerate(k) if t]
        if len(supp)==1:
            return False
        if critical in supp and priority:
            supp.remove(critical)
        for i,j in permutations(supp,2):
            choices[i,j]=None
    def score(pair):
        i,j=pair
        a,b=rays[i],rays[j]
        x,y=sum(a),sum(b)
        return Fraction(sum((t*y-u*x)**2 for t,u in zip(a,b)),(x*y)**2)
    i,j=max(choices,key=score)
    for a,b in ((i,j),(j,i)):
        sub=[[2*t for t in row] for row in rays]
        sub[b]=[x+y for x,y in zip(rays[i],rays[j])]
        if not recurse(midpoint(f,a,b),stats,d+1,sub,
                       -1 if b==critical else critical):
            return False
    return True


def verify(p,values,base):
    V=polynomial(p,values,base)
    for a in range(3):
        f=difference(p,V,base,a)
        nodes=depth=0
        for perm in permutations(range(4)):
            g=chart(f,perm)
            if a==0:
                assert all(c==Ring() for k,c in g.items() if k[perm[0]]>=p-1)
            rays=[[x if perm.index(j)>=perm.index(i) else 0
                   for j,x in enumerate((3383,1839,1000,5222))] for i in range(4)]
            stats=Counter()
            assert recurse(g,stats,0,rays,perm[0] if a==0 else -1),(p,a,perm,stats)
            nodes+=stats["nodes"]
            depth=max(depth,stats["depth"])
        print(f"p={p} receiving slot={a+1} charts=24 nodes={nodes} max_depth={depth}",flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify(4,[0,289834,476189,155256,0,440811,477697,427895,439778,
              528517,177788,660070,314153,450655,0],10**6)
    print("PASS")
