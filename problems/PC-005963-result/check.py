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
                q=comb(k,h)*comb(4-k,l-h)*5**(4-d)*(y*g)**d*(-1)**(l-h)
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
def FI(p,d,M):
    z=F(0)
    for row in M:
        a=dot(row,p);b=dot(row,d)
        if a:z+=F(b*b,a)
        else:check(b==0)
    return z
def scan(t,g):
    best=[[(-1,None) for _ in range(3)] for _ in cases]
    for angle in (-2,0,2):
      for i,j in settings:
        W=rot(i,j)
        for l,h in settings:
            if not -h<=l<h:continue  # modulo output relabeling
            V=rot(l,h)
            records=[]
            for y in (1,-1):
                a,z=prep(t,g,y)
                b=rotate(W,center(a,1,angle))
                z*=(25+angle*angle)**2
                f=rotate(V,b)
                df=rotate(V,[((2-k)*v,-(2-k)*u) for k,(u,v) in enumerate(b)])
                p=[comb(4,k)*dot(v,v) for k,v in enumerate(f)]
                d=[2*comb(4,k)*dot(v,w) for k,(v,w) in enumerate(zip(f,df))]
                check(sum(d)==0)
                records.append((p,d))
            total=[[a+b for a,b in zip(x,y)] for x,y in zip(*records)]
            den=2*(z*(i*i+j*j)**2*(l*l+h*h)**2)**2
            check(sum(total[0])==den)
            for no,((tr,e,fl),M) in enumerate(zip(cases,mat)):
                # outcome +, outcome -, unobserved
                for r,(p,d) in enumerate(records+[total]):
                    val=FI(p,d,M)/(den*1000**4)
                    if val>best[no][r][0]:best[no][r]=(val,(angle,i,j,l,h))
    return [(e*(v[0][0]+v[1][0])/10+(10-e)*v[2][0]/10,[x[1] for x in v]) for v,(_,e,_) in zip(best,cases)]
out={(t,g):scan(t,g) for t in range(len(twists)) for g in range(3)}
for i,cs in enumerate(cases):
    print('settings',cs)
    values=[]
    for alg in range(3):
        val,key,angles=max((v[i][0],k,v[i][1]) for k,v in out.items() if (k[1]==0,k[0]==0,True)[alg])
        values.append(val)
        print(alg,'%.8f'%float(val),key,angles)
    check((values[2]>max(values[:2]))==(i<3))
    check((values[2]>4)==(i<4))
# Same maximizing strengths at eta=1 and .9. Extrapolate the fixed-setting value to .5.
check(5*out[5,1][2][0]-4*out[5,1][1][0]>out[4,0][1][0])
