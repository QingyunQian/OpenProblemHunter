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
    Y=set(range(-8,9,8//d))
    X={F(j,6*d) for j in range(-6*d,6*d)}|{F(i,j) for i,j in settings if -j<=i<j}
    return T,Y,X
grids=[levels(d) for d in (1,2,4)]
T,Y,X=map(sorted,grids[-1])
twists=[(z.denominator**2-z.numerator**2,2*z.numerator*z.denominator,z.denominator**2+z.numerator**2) for z in T]
U={x:rot(x.numerator,x.denominator) for x in X}
V=rot(-1,1)
matrices=[]
# At T=1/2 each survivor count k has probability binom(4,k)/16.
for eps in (1,2,3):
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
for level in range(3):
    print('library',level,[len(r) for r in grids[level]],flush=True)
    D=table(level)
    for tr,e,fl in [(10,10,1),(9,10,1),(9,9,1),(9,5,1),(8,9,2),(7,7,3)]:
        row=[optimize(D,tr*10000,e*10,fl,m) for m in range(4)]
        print(tr,e,fl,*('%.8f'%float(v) for v,k in row),flush=True)
        if tr==9 and e==9:print('witnesses',*[k for v,k in row])
    for eta,ep in [(100,1),(90,1),(50,1),(90,2),(70,3)]:
        print('shot',eta,ep,*[threshold(D,eta,ep,m) for m in range(3)],flush=True)
    for e in (60,70,80,85,90):
        print('eff',e,'active %.8f'%float(optimize(D,90000,e,1,3)[0]))

    if level==2:
        for e,f in [(100,1),(90,1),(50,1),(90,2),(70,3)]:
            lo,hi=threshold(D,e,f,0)
            q=optimize(D,hi,e,f,3)[0]
            check(q+F(20,S)<4 and threshold(D,e,f,2)==(lo,hi))
            print('active upper bracket',e,f,'%.7f'%float(q+F(20,S)))
        for eta in (86,87,90,100):
            a,b,c,d=[optimize(D,90000,eta,1,m)[0] for m in range(4)]
            print('efficiency',eta,'active minus twist %.8f'%float(d-a))
            check((d+F(20,S)<a and eta==86) or (d>a+F(20,S) and eta>=87))
