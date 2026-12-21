"""Alternative check of the infinite-time result, independent of verify.py."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
if not __debug__:
    raise SystemExit("Assertions required")
z = list(map(F,Path(__file__).with_name('seed8').read_text().split()))
a,b = F(7,5),F(3,10)
# Solve the cyclic derivative equation by shooting.
def advance(p,q,r):
    u = [p,q]
    for x,c in zip(z,r):
        u.append(b*u[-2]-2*a*x*u[-1]+c)
    return u

R = [0]*8
s,t = advance(1,0,R)[-2:]
u,v = advance(0,1,R)[-2:]
s -= 1
v -= 1
def column(i):
    r = [int(j==i) for j in range(8)]
    y,w = advance(0,0,r)[-2:]
    p,q = (u*w-v*y)/(s*v-t*u),(t*y-s*w)/(s*v-t*u)
    out = advance(p,q,r)
    assert out[:2] == out[-2:]
    return out[1:-1]
cols = [column(i) for i in range(8)]
assert max(sum(map(abs,r)) for r in cols+list(zip(*cols))) < 40
e = F(1,10**18)
assert all(abs(z[(i+1)%8]+a*x*x-b*z[i-1]-1)<e/50 for i,x in enumerate(z))
assert 40*(e/50+a*e*e)<e and 40*2*a*e<1
c = sum(z)/8
assert c+e<F(809823371,10**10)
h = [F(t,10**12) for t in [-234301756054,2765649164146,-1072868552320,-36659826515,
                             186472408451,1771025005911,-1582771022453,452513928762]]
assert all(abs(1+h[i-1]+2*a*x*h[i]-b*h[(i+1)%8])<F(1,10**10) for i,x in enumerate(z))
# The transpose inverse at the true root has norm <41, so |h-error| < 1e-8.
Q = [(-210,194,198),(-72,13,167),(-103,180,212),(-58,-82,252),
     (-18,-65,262),(-8,-156,-19),(-289,383,93),(-177,296,60)]
# Evaluate the quadratic form on the coordinate axes and (1,1)
# then take worst cases in the uncertainty box.
def quad(i,x,y):
    l,m,k=Q[i]
    return (l*x*x+2*m*x*y+k*y*y)/100

for i in range(8):
    j=(i+1)%8
    for dx,dh in product([-e,e],[-F(1,10**8),F(1,10**8)]):
        f=-2*a*(z[i]+dx)
        def P(x,y):
            return quad(i,x,y)+a*(h[i]+dh)*x*x-quad(j,f*x+y,b*x)
        p,r=P(F(1),F(0)),P(F(0),F(1))
        m=(P(F(1),F(1))-p-r)/2
        l,o,_=Q[j]
        penalty=2*a*(abs(l*f+o*b)+abs(l))/1000+a*a*abs(l)/10000
        assert min(p-penalty,r)-abs(m)>F(4,5)
    assert abs(Q[j][0]) < 400
    # Dependence of P(1,0) on f has curvature <=8, so endpoint
    # interpolation costs < 1e-30. P(0,1) is constant, m is affine.
print('independent shooting and polynomial checks passed')

n=400
M=10**8
# From level 25 refine retained squares in the x, previous-x plane.
K=set(product(range(-34,34),repeat=2))
for d in [25,50,100,200,400]:
    if d!=25:
        K={(2*i+l,2*j+r) for i,j in K for l,r in product(range(2),repeat=2)}
    # Supporting half-plane 92x+27y >= -111.02. A gives
    # 92*(-1.33)+27*.42 = -111.02, and D gives the same.
    K={(i,j) for i,j in K if 9200*(i+1)+810*(j+1)>=-11102*d}
    E=[]
    for i,j in sorted(K):
        left=10*d*d+3*d*j-max(14*i*i,14*(i+1)**2)
        right=10*d*d+3*d*(j+1)-min(14*i*i,14*(i+1)**2)
        for k in range(left//(10*d),1+right//(10*d)):
            if (k,i) in K:
                E.append(((i,j),(k,i)))
    while True:
        keep={p for p,q in E}&{q for p,q in E}
        if keep==K:
            break
        K=keep
        E=[(p,q) for p,q in E if p in K and q in K]
print('mesh',n,'cells',len(K),'arcs',len(E))
def info(i,j):
    x,y=F(2*i+1,2*n),b*F(2*j+1,2*n)
    for k in range(8):
        X,Y=x-z[k],y-b*z[k-1]
        if max(abs(X),abs(Y))<F(9,100):
            V=sum(z[:k])-k*c+h[k-1]*X+h[k]*Y+quad(k,X,Y)
            # On |X|,|Y| <= .1 both derivatives have magnitude < 5.
            # 5*(.5+.15)/n + coefficient errors < 4/n.
            assert abs(h[k-1])+F(abs(Q[k][0])+abs(Q[k][1]),500)<F(49,10)
            assert abs(h[k])+F(abs(Q[k][1])+abs(Q[k][2]),500)<F(49,10)
            return k,(V*M)//1,4*M//n+1
    return -1,0,0

Z={p:info(*p) for p in K}
W=[]
for p,q in E:
    k,t,l=Z[p]
    j,r,herr=Z[q]
    w=0 if k>=0 and j==(k+1)%8 else p[0]*M//n-8098234+t-l-r-herr
    W.append((p,q,w))
# Longest required corrections on the reversed graph.
price=dict.fromkeys(K,0)
for step in range(100):
    P0=price.copy()
    for p,q,w in W:
        price[p]=max(price[p],P0[q]-w)
    if P0==price:
        break
assert all(price[p]+w>=price[q] for p,q,w in W)
print('independent global check passed, iterations',step+1)
