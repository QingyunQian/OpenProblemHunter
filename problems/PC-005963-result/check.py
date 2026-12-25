def check(value):
    if not value: raise ArithmeticError("test failed")

from math import comb,gcd,prod
from fractions import Fraction as F
twists=[(1,0,1),(399,40,401),(60,11,61),(24,7,25),(12,5,13),(4,3,5)]
settings=[(i,j) for i in range(-4,5) for j in range(1,5) if gcd(i,j)==1]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mult(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c
def rot(i,j):
    rows=[]
    for k in range(5):
        row=[]
        for l in range(5):
            a=b=0
            for h in range(max(0,k+l-4),min(k,l)+1):
                d=k+l-2*h
                z=comb(k,h)*comb(4-k,l-h)*j**(4-d)*i**d
                a+=z*(1,0,-1,0)[d%4];b+=z*(0,-1,0,1)[d%4]
            row.append((a,b))
        rows.append(row)
    return rows
def center(v,y,g):
    u=[]
    for k in range(5):
        t=(0,0)
        for l in range(5):
            for h in range(max(0,k+l-4),min(k,l)+1):
                d=k+l-2*h
                q=comb(k,h)*comb(4-k,l-h)*20**(4-d)*(y*g)**d*(-1)**(l-h)
                a,b=v[l]
                t=(t[0]+a*q,t[1]+b*q)
        u.append(t)
    return u
def rotate(M,v):
    return [(sum(x*a-y*b for (x,y),(a,b) in zip(row,v)),sum(y*a+x*b for (x,y),(a,b) in zip(row,v))) for row in M]
def noise(trans,flip):
    # trans in tenths, flip in hundredths
    cols=[]
    for k in range(5):
        p={(0,0):1}
        for r in range(4):
            q={}
            for (a,b),h in p.items():
                for da,db,w in ((0,0,(10-trans)*100),(1,0,trans*(flip if r<k else 100-flip)),(0,1,trans*(100-flip if r<k else flip))):
                    q[a+da,b+db]=q.get((a+da,b+db),0)+w*h
            p=q
        check(sum(p.values())==1000**4)
        cols.append(p)
    return [[c[x] for c in cols] for x in p]
cases=[(10,10,1),(9,10,1),(9,9,1),(8,9,2),(7,7,3)]
mat=[noise(t,z) for t,e,z in cases]
def prep(t,g,y):
    x,w,r=twists[t]
    v=[]
    h=prod(100+(g*m)**2 for m in (0,1,2))
    for k in range(5):
        m=2-k
        a=(1,0)
        for _ in range(m*m):a=mult(a,(x,w))
        l=g*m
        q=(100-l*l+20*y*l)*(h//(100+l*l))*r**(4-m*m)
        v.append((q*a[0],q*a[1]))
    return v,4*h*r**4

S=10**12
# Enumerate control library with a calibrated exit pulse. Each grid nests.
def levels(d):
    T=set([F(j,60*d) for j in range(20*d+1)]+[F(1,j) for j in (7,11)])
    Y=set(range(-8,9,1 if d==4 else 2))
    X={F(j,6*d) for j in range(-6*d,6*d)}|{F(i,j) for i,j in settings if -j<=i<j}
    return T,Y,X
grids=[levels(4)]
T,Y,X=map(sorted,grids[-1])
twists=[(z.denominator**2-z.numerator**2,2*z.numerator*z.denominator,z.denominator**2+z.numerator**2) for z in T]
U={x:rot(x.numerator,x.denominator) for x in X}
V=rot(-1,1)
matrices=[]
# At T=1/2 each survivor count k has probability binom(4,k)/16.
for eps in (1,):
    rows=[]
    for row in noise(5,eps):
        # Regenerate count-pair order below using the same recursion.
        rows.append(row)
    keys={(0,0):0}
    for _ in range(4):
        keys={(a+x,b+y):0 for a,b in keys for x,y in ((0,0),(1,0),(0,1))}
    matrices.append([(a+b,row) for (a,b),row in zip(keys,rows)])
    for k in range(5):
        for j in range(5):
            check(sum(v[j] for l,v in matrices[-1] if l==k)*16==comb(4,k)*1000**4)
def arrays(w,x):
    b=rotate(U[x],w)
    f=rotate(V,b)
    df=rotate(V,[((2-k)*v,-(2-k)*u) for k,(u,v) in enumerate(b)])
    p=[comb(4,k)*dot(v,v) for k,v in enumerate(f)]
    d=[2*comb(4,k)*dot(v,w) for k,(v,w) in enumerate(zip(f,df))]
    check(sum(d)==0)
    return p,d
def coeff(p,d,den,rows):
    p0,p1,p2,p3,p4=p
    d0,d1,d2,d3,d4=d
    z=[0]*5
    for k,(a,b,c,e,f) in rows:
        if not k:continue
        h=a*p0+b*p1+c*p2+e*p3+f*p4
        v=a*d0+b*d1+c*d2+e*d3+f*d4
        z[k]+=(16*S*v*v)//(h*den)
    return z[1:]
def frontier(q,v,setting):
    a,b,c,d=v
    if any(x>=a and y>=b and z>=c and w>=d for (x,y,z,w),_ in q):return
    q[:]=[(r,i) for r,i in q if not all(x>=y for x,y in zip(v,r))]
    q.append((v,setting))
def table(level):
    ts,ys,xs=grids[level]
    out={}
    for t in sorted(ts):
      for g in range(3):
        pre=[prep(T.index(t),g,k) for k in (1,-1)]
        # The global path swap maps the - branch to + with opposite y angle.
        Q=[[[],[]] for _ in matrices]
        for y in sorted(ys):
          w=[center(a,1,y) for a,z in pre]
          for x in sorted(xs):
            px,dx=arrays(w[0],x)
            py,dy=arrays(w[1],x)
            base=pre[0][1]*(400+y*y)**2*(x.numerator**2+x.denominator**2)**2*4
            den=2*base**2
            check(sum(px)==sum(py)==den//2)
            pe=[a+b for a,b in zip(px,py)]
            de=[a+b for a,b in zip(dx,dy)]
            for ec,M in enumerate(matrices):
                for r,(p,d,fac) in enumerate(((px,dx,den//2),(pe,de,den))):
                    v=coeff(p,d,fac*1000**4,M)
                    frontier(Q[ec][r],v,(y,x))
        out[t,g]=Q
    return out
def optimize(D,trans,eta,eps,mode):
    a,b=trans,100000-trans
    u,v,w,x=[a**k*b**(4-k) for k in range(1,5)]
    def fit(q):
        return max((f*u+g*v+h*w+i*x,s) for (f,g,h,i),s in q)
    best=(-1,)
    for (t,g),Q in D.items():
        if (mode==0 and g) or (mode==1 and t) or (mode==3 and (not t or not g)):continue
        (p,r),(q,h)=map(fit,Q[eps-1])
        best=max(best,(p*eta+q*(100-eta),t,g,r,h))
    return F(best[0],100*S*100000**4),best[1:]
def threshold(D,eta,eps,m):
    low,high=0,100000
    if optimize(D,high,eta,eps,m)[0]+F(20,S)<4:return 'none'
    while low+1<high:
        mid=(low+high)//2
        if optimize(D,mid,eta,eps,m)[0]>4:high=mid
        else:low=mid
    check(optimize(D,low,eta,eps,m)[0]+F(20,S)<4<optimize(D,high,eta,eps,m)[0])
    return (low,high)

# Refined limited controls. The smaller ranges are a sensitivity audit only.
D=table(0)
print('capped sizes',len(T),len(Y),len(X))
for eta in [0,50,70,75,80,81,82,83,84,85,86,87,90,100]:
    row=[optimize(D,90000,eta,1,m) for m in range(4)]
    print('eta',eta,'twist, QND, union, active',*[round(float(s),9) for s,k in row])
    if eta in (86,90):print('witness',row[-1][1])
print('shot at .9 efficiency',*[threshold(D,90,1,m) for m in range(4)])
lo,hi=0,1000000
tw=optimize(D,90000,100,1,0)[0]
while hi-lo>1:
    mid=(hi+lo)//2
    if optimize(D,90000,F(mid,10000),1,3)[0]>tw:hi=mid
    else:lo=mid
check(optimize(D,90000,F(lo,10000),1,3)[0]+F(20,S)<tw)
check(optimize(D,90000,F(hi,10000),1,3)[0]>tw+F(20,S))
print('crossing bracket in millionths',lo,hi)
from itertools import product as tuples
def caps(n,T,lam):
    A=sum(F(k*comb(n,k),(n-1)*(n-k))*T**k*(1-T)**(n-k) for k in range(1,n))
    for j in range(n+1):
        m=n-2*j
        u=lam**(2*j)
        v=lam**(2*(n-j))
        R=m*m-2*m*n*(u-v)+n*n*(u+v-2*lam**(2*n))
        # Independent loss bound by explicit hypergeometric sum.
        W=F(0)
        for k in range(n):
            for h in range(max(0,k-(n-j)),min(k,j)+1):
                kept=k-2*h
                W+=comb(j,h)*comb(n-j,k-h)*T**k*(1-T)**(n-k)*(kept-F(k,n-k)*(m-kept))**2
        check(W==A*(n*n-m*m))
        yield R*T**n+W
for n in range(2,10):
    for T0 in (F(3,4),F(43,50),F(9,10),F(1)):
        lam=F(49,50)
        v=list(caps(n,T0,lam))
        check(v[0]==n*n*T0**n*lam**(2*n) and v==v[::-1])
        if n==4:
            print('continuous control certificate',T0,[round(float(t),9) for t in v[:3]])
            if T0>=F(43,50):check(v[0]>max(v[1:-1]))

# Both signs of pi twist. Denominators are exact integer amplitude scales.
U[F(0)]=rot(0,1)
for sign in (-1,1):
    twists.append((0,sign,1))
    pre,den=prep(len(twists)-1,0,1)
    p,d=arrays(center(pre,1,20),F(0))
    den*=(400+20**2)**2*4
    check(sum(p)==den**2)
    check(all(16*p[k]==den**2*comb(4,k) for k in range(5)))
    check(all(d[k]==(-1)**k*4*p[k] or d[k]==-(-1)**k*4*p[k] for k in range(5)))
    check(all(d[k]*p[0]==(-1)**k*d[0]*p[k] for k in range(5)))
    for trans in (8,9,10):
        channel=noise(trans,1)
        info=sum(F(dot(r,d)**2,dot(r,p)*den**2*1000**4) for r in channel if dot(r,p))
        check(info==16*F(trans,10)**4*F(49,50)**8)
    print('parity and noisy score verified',sign)

# Wide library, QND-only needs enumeration. The joint and pure-twist maxima
# follow directly from the saturating pulse and the continuous upper bound.
grids[0]=({F(0)},set(range(-20,21)),set(X))
Q=table(0)
for eta in (0,86,90,100):
    q,w=optimize(Q,90000,eta,1,1)
    check(q+F(20,S)<16*F(9,10)**4*F(49,50)**8)
    print("wide QND-only",eta,round(float(q),9),w)
for g in (1,2):
    v0,_=prep(0,g,1)
    mean=sum((2-k)*comb(4,k)*dot(a,a) for k,a in enumerate(v0))
    check(mean>0)
print("nonzero conditional polarization for both active pointer strengths")

check((lo,hi)==(826756,826757))
check([threshold(D,90,1,m) for m in range(4)]==[(73113,73114),(82790,82791),(73113,73114),(74802,74803)])
for eta,y in [(86,6.626506881),(90,6.682170790)]:
    check(abs(float(optimize(D,90000,eta,1,3)[0])-y)<1e-8)
check(abs(float(optimize(Q,90000,90,1,1)[0])-4.470210086)<1e-8)
