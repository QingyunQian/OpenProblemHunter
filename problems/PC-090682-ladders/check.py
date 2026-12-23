def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
def test(w,h,leg,rung,edge=0,it=84):
    n=w*h
    parity=sum(1<<i for i in range(n) if (i%w+i//w)%2)
    states=[parity ^ sum(1<<i for i in c) for c in combinations(range(n),n//2)]
    idx={x:i for i,x in enumerate(states)}
    bonds=[(x+y*w,x+y*w+1,rung[y]) for y in range(h) for x in range(w-1)]+[(x+y*w,x+y*w+w,leg[y]) for y in range(h-1) for x in range(w)]
    cut=[((i%w in (0,w-1))+(i//w in (0,h-1))) for i in range(n)]
    z=lambda s,i:1-2*((s>>i)&1)
    shift=sum(b[2] for b in bonds)
    rows=[]
    for s in states:
        diag=shift
        r=[]
        for i,j,a in bonds:
            if z(s,i)==z(s,j):
                r.append((idx[s^(1<<i)^(1<<j)],2*a))
                diag+=a
            else:diag-=a
        rows.append((diag,r))
    field=[edge*sum(cut[i]*z(s,i) for i in range(n)) for s in states]
    def op(v):
        return [x*d+sum(a*v[j] for j,a in r) for x,(d,r) in zip(v,rows)]
    v=[1]*len(states)
    for _ in range(it):
        v=[max(1,b+x*y) for b,x,y in zip(op(v),v,field)]
        k=max(0,max(v).bit_length()-96)
        v=[max(1,x>>k) for x in v]
    u=op(v)
    if not edge:
        check(sum(leg)==sum(rung))
        check(all(10000*(y-shift*x)<=5862*8*x*sum(leg) for x,y in zip(v,u)))
        print('ladder lower bound -0.5862',len(v))
        return
    norm=sum(x*x for x in v)
    m=[sum(x*x*z(s,i) for x,s in zip(v,states)) for i in range(n)]
    cross=sum(m[y*w]*m[y*w+w-1] for y in range(h))+sum(m[x]*m[n-w+x] for x in range(w))
    check(all(a==leg[0] for i,j,a in bonds))
    gain=sum(x*(y-shift*x) for x,y in zip(v,u))*norm+cross*leg[0]
    den=4*n*leg[0]*norm*norm
    check(1000*gain>=624*den)
    print('full lattice upper bound -0.624',len(v))
test(4,4,[10]*3,[10]*4,8)
test(2,7,[3,8,12,12,8,3],[1,6,10,12,10,6,1],it=167)
from itertools import combinations
def unfold():
    n=20
    rep={}
    # central square 0..3, four arms with 2x2 vertices
    def index(i,l,j):return 4+4*(i%4)+2*l+j
    for c in combinations(range(n),10):
        s=sum(1<<i for i in c)
        if s in rep:continue
        for k in range(4):
            for d in (1,-1):
                perm=[(k+d*i)%4 for i in range(4)]+[index(k+d*i-(d<0),l,j^(d<0)) for i in range(4) for l in range(2) for j in range(2)]
                x=sum(1<<perm[i] for i in c)
                rep[x]=rep[x^((1<<20)-1)]=s
    keys=sorted(set(rep.values()))
    a={x:i for i,x in enumerate(keys)}
    bonds=[]
    for i in range(4):
        bonds.append((i,(i+1)%4,0))
        for j in (0,1):
            bonds.extend([((i+j)%4,index(i,0,j),0),(index(i,0,j),index(i,1,j),1)])
        for l in (0,1):bonds.append((index(i,l,0),index(i,l,1),2+l))
    rows=[]
    for x in keys:
        rows.append([(a[rep[x^(1<<i)^(1<<j)]],t) for i,j,t in bonds if ((x>>i)^(x>>j))&1])
    return rows
def star(rows,x,it):
    weight=[100,50,x,100-x]
    v=[1]*len(rows)
    rn=[[(j,weight[t]) for j,t in row] for row in rows]
    def op(v):return [sum(w*(z+v[j]) for j,w in r) for z,r in zip(v,rn)]
    for _ in range(it):
        u=op(v)
        k=max(0,max(u).bit_length()-95)
        v=[max(1,y>>k) for y in u]
    check(all(10000*b<=(5*10000+12*6143)*200*a for a,b in zip(v,op(v))))
    print('three-site mask lower bound -0.6143',len(v))
star(unfold(),94,175)
from fractions import Fraction as F
f=F(66804,100000)
d=min((f-F(1,2))/2,f-F(5862,10000),3*(f-F(6143,10000))/2)
check(F(121,20)*(F(1,8)+d/2)>1)
check(F(149,20)*(F(1,8)+(F(624,1000)-F(5862,10000))/4)>1)
print('thresholds 6.05 and 7.45 passed')
