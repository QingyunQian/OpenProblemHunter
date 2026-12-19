"""Exact integer cone calculation. Frequency inputs are in decihertz."""
from math import gcd,lcm
from fractions import Fraction as F
from itertools import product
from math import pi
import sys
# An independent exact active-rank test may be enabled with --rank.
def rank3(rows):
    piv=[]
    for v in rows:
        for j,p in piv:
            if v[j]:v=diff(mul(p[j],v),mul(v[j],p))
        if any(v):piv.append((next(j for j,x in enumerate(v) if x),prim(v)))
        if len(piv)==3:return True
    return False

# Door et al. Tables I and XV. Ono et al. Table II. Figueroa et al. Table I.
eta=[976715921749,988355799258,10**12,1011649212140,1023305557965]
rows=[
([21790988680,20448512810,15830641493,15090531958],[53,49,48,47]),
([-44381596711,-41491905011,-31323204581,-29763920453],[157]*4),
([13584844762,22684865926,9927145866,9469217749],[22,19,21,29]),
([17817853600,16720215100,12944544400,12339421900],[7100,3000,2400,3100]),
([36775462513,23002357118,10067356278,-9603033206],[68,57,49,70]),
([-45646006189,-28106656851,-11806176576,11157700953],[67,80,52,58])]
ds={
1:"314941096838754.4 -2571409426668460.5 -312730940277077.6 41363423961625.695",
100:"313713223754497.7 -2563969680971037.5 -310519664492137.25 41801954702786.555",
10000:"-53135793622491.055 68784591261563.305 -8440014196795.924 -40882557593630.83",
1000000:"-7939928663244.745 20539381981880.473 -4930494151686.425 -7245790266413.627",
100000000:"-4923184224.180642 12117018040.460941 -3251693925.4536247 -4526134700.21715"}
unit=[tuple(int(i==j) for i in range(5)) for j in range(5)]
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def mul(a,v):return tuple(a*b for b in v)
def add(*vec):return tuple(map(sum,zip(*vec)))
def diff(a,b):return add(a,mul(-1,b))
def prim(u):
    g=gcd(*u)
    return tuple(x//g for x in u)
def integral(v):
    k=lcm(*(a.denominator for a in v))
    return prim([int(k*a) for a in v])
def clip(rays,w):
    """Section by w.x>=0. Each mask lists active inequalities, numbered locally."""
    R,plus,minus={},[],[]
    for r,mask in rays.items():
        z=dot(w,r)
        if z>=0:R[r]=mask|(clip.bit if not z else 0)
        if z>0:plus.append((r,mask,z))
        if z<0:minus.append((r,mask,z))
    for p,a,x in plus:
        for q,b,y in minus:
            # Adjacent rays in 5 coordinates share at least three active normals.
            common=a&b
            if common.bit_count()<3:continue
            if '--rank' in sys.argv:
                if not rank3([w for i,w in enumerate(clip.normals) if (common>>i)&1]):continue
            elif any((c&common)==common for u,c in rays.items() if u!=p and u!=q):continue
            t=prim(add(mul(x,q),mul(-y,p)))
            R[t]=common|clip.bit
    clip.normals.append(w)
    clip.bit*=2
    return R
v1,v2,v3,v4,Q=unit
adj=unit[:4]
ono=[v1,v2,diff(v3,v2),v4]
green=[v1,diff(v2,v1),diff(v3,v2),mul(-1,v4)]
iso=[v1,diff(v2,v1),diff(v3,v2),diff(v4,v3),mul(-1,v4)]
h=mul(-2,add(*adj))
def signed(rays,vec):
    d=[dot(r,vec) for r in rays]
    if min(d)>=0:return [(rays,vec)]
    if max(d)<=0:return [(rays,mul(-1,vec))]
    return [(clip(rays,z),z) for z in [vec,mul(-1,vec)]]
def regions(k):
    for s in product([-1,1],repeat=5):
        clip.bit=32
        clip.normals=unit.copy()
        R={mul(b,u):31^(1<<i) for i,(b,u) in enumerate(zip(s,unit))}
        R=clip(R,h)
        if not R:continue
        bags=[(R,[])]
        for u in iso:
            bags=[(T,B+[z]) for X,B in bags for T,z in signed(X,u)]
        for X,B in bags:
            for side in [-1,1]:
                terms=[]
                for i,(a,b,e) in enumerate(zip(iso,B,eta)):
                    t=4*k if i!=2 else 0
                    terms.append(mul(F(10**12,e-t if mul(side,a)==b else e+t),mul(side,a)))
                X=clip(X,integral(add(*terms)))
                if not X:break
            if X:yield X,B,s
def run(k,extra,percent,mass,lines=4,witness=False,blue=False):
    D=list(map(F,ds[mass].split()))
    # In the null tests the 507 and 431 nm electronic coefficient is unnecessary.
    inputs=rows
    if blue:
        assert mass==1 and lines==5
        # Ishiyama et al. arXiv:2505.04154 Table S7 TW, in 10^3 THz.
        # In this branch q is alpha_NP, without division by alpha_EM.
        D=[10**15*F(x) for x in "40.545 -293.02 -42.333 9.3176 -206.53".split()]
        inputs=rows[:4]+[rows[5]]
    elif lines>=5:D.extend([0]*(lines-4))
    intervals=[]
    for R,B,s in regions(k):
        if lines>=5 and not blue:
            R=clip(R,mul(-s[4],Q))
            if not R:continue
        for i,((y,dy),d) in enumerate(zip(inputs[:lines],D)):
            a=ono if i==2 else green if i>=4 else adj
            b=[mul(sign,u) for sign,u in zip(s,a)]
            if i==2:b[2]=B[2]
            if i>=4:b=[B[0],B[1],B[2],B[4]]
            err=add(*(mul(k*e+10*extra,u) for e,u in zip(dy,b)),mul(s[4]*abs(d)*10*F(percent,100),Q))
            res=add(*(mul(e,u) for e,u in zip(y,a)),mul(-10*d,Q))
            for side in [-1,1]:
                R=clip(R,integral(add(err,mul(side,res))))
                if not R:break
            if not R:break
        if not R:continue
        vals=[]
        for r in R:
            a=dot(h,r)
            assert a>=0
            # All four input boxes must be simultaneously attainable.
            u=[dot(v,r) for v in iso]
            for sign in [-1,1]:
                assert sum(F(sign*x*10**12,e-(4*k if j!=2 else 0)*(1 if sign*x>=0 else -1)) for j,(x,e) in enumerate(zip(u,eta)))>=0
            for i,((y,dy),d) in enumerate(zip(inputs[:lines],D)):
                t=[dot(v,r) for v in (ono if i==2 else green if i>=4 else adj)]
                assert abs(dot(y,t)-10*d*r[4])<=sum(abs(x)*(k*e+10*extra) for x,e in zip(t,dy))+abs(10*d*r[4])*F(percent,100)
            if not a and not r[4]:return [(-float("inf"),float("inf"))]
            if a:vals.append(F(r[4],a))
            else:vals.append(s[4]*float("inf"))
        if any(isinstance(x,F) for x in vals):
            intervals.append((min(vals),max(vals)))
            if witness:print("rays",list(R))
    merged=[]
    for x,y in sorted(intervals):
        if merged and x<=merged[-1][1]:merged[-1]=(merged[-1][0],max(y,merged[-1][1]))
        else:merged.append((x,y))
    return merged

def null(k,e,lines):
    return any(a<=0<=b for a,b in run(k,e,0,1,lines))

if __name__=="__main__":
    conversion=4*pi/137.035999
    for n in [3,4,5,6]:
        l,u=F(0),F(2048)
        assert not null(3,l,n) and null(3,u,n)
        for _ in range(20):
            x=(l+u)/2
            if null(3,x,n):u=x
            else:l=x
        print(n,"lines: extra Hz required for zero force in (lo,hi]",float(l),float(u),flush=True)
    for k,e,p in [(1,0,0),(3,0,0),(3,0,20),(3,100,20)]:
        for m in ds:
            a=run(k,e,p,m)
            assert (not a)==(k==1)
            print("k,extra_Hz,D_percent,m_eV, intervals:",k,e,p,m,[(float(x)*conversion,float(y)*conversion) for x,y in a],flush=True)
            if "--witness" in sys.argv:
                print("exact intervals in alpha_NP/alpha_EM",a)
                run(k,e,p,m,witness=True)
    # Independently solve the zero-error three-line problem by determinants.

    def det(rows):
        if len(rows)==1:return rows[0][0]
        return sum((-1)**i*r[0]*det([u[1:] for j,u in enumerate(rows) if j!=i]) for i,r in enumerate(rows))
    u=[F(10**12,x) for x in eta]
    M=[list(map(F,row[0])) for row in rows[:3]]
    M[2][1]-=M[2][2]
    den=det(M+[[x-y for x,y in zip(u,u[1:])]])
    for m,dd in ds.items():
        mat=M+[[x-y for x,y in zip(u,u[1:])]]
        new=[add(u,mul(20*F(d),(1,)*4)) for u,d in zip(mat,dd.split()[:3])]+[mat[3]]
        q=den/(den-det(new))
        assert run(0,0,0,m,3)==[(q,q)]
    print("five exact determinant cross-checks passed")

    # Alternative set at one eV. Here Q/(h.v) is alpha_NP.
    for pct in (0,20):
        def alt(e):return run(3,e,pct,1,5,blue=True)
        l,u=F(-1),F(256)
        if alt(0):l=u=F(0)
        else:
            l=F(0)
            assert alt(u)
            for _ in range(16):
                x=(l+u)/2
                if alt(x):u=x
                else:l=x
        print("S7 1 eV percent, infimum extra Hz for any coupling (bracket)",pct,float(l),float(u))
        for e in [0,100,141]:
            print("S7 percent, extra Hz, intervals",pct,e,[(float(x)*4*pi,float(y)*4*pi) for x,y in alt(e)])
    # Sensitivity of boundedness to independent relative electronic errors.
    from math import isinf
    def unbounded(pct):
        return any(isinf(x) or isinf(y) for x,y in run(3,0,pct,1,5,blue=True))
    l,u=F(0),F(20)
    assert not unbounded(l) and unbounded(u)
    for _ in range(15):
        t=(l+u)/2
        if unbounded(t):u=t
        else:l=t
    print("S7 breakdown for unbounded tails, percent bracket",float(l),float(u))
    if "--witness" in sys.argv:
        print("six-line upper feasibility witness")
        run(3,F(71749,512),0,1,6,witness=True)
        print("S7 independent 20 percent tail witnesses")
        run(3,0,20,1,5,True,True)
