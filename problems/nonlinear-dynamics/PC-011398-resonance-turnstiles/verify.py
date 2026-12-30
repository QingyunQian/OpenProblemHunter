"""PC-11398. Python 3, mpmath. No files or network."""
import math as m
from random import Random
from mpmath import iv

w, a, c = .05, .001, .0001
N = 256
# T=1. Integrate exactly over momenta, then midpoint in Q.
flux = [[0.]*4 for _ in range(4)]
for i in range(N):
    for j in range(N):
        q, r = (i+.5)/N, (j+.5)/N
        both = c*m.sin(m.tau*(q+r))
        def one(x):
            d = abs(a*m.sin(m.tau*x)+both)
            return [[1-2*w-d,d],[d,2*w-d]]
        M, L = one(q), one(r)
        for u in range(4):
            for v in range(4):
                flux[u][v] += M[u%2][v%2]*L[u//2][v//2]/N**2
for u,row in enumerate(flux):
    vol = (.1 if u%2 else .9)*(.1 if u//2 else .9)
    assert abs(sum(row)-vol) < 1.e-12
    print(u, *(f'{x:.10g}' for x in row))
lo = (2*a/m.pi)**2 - (2*a+c)*c
hi = (2*a/m.pi)**2 + (2*a+c)*c
assert 0 < lo < flux[1][2] < hi
print('double-flip bounds', lo,hi)
# T=12. Search for one interior point of every lobe near the +,+ corner.
T = 12
def scores(x,y,u,v,sin,tau):
    X,Y = x,y
    for _ in range(T):
        x,y = x+u,y+v
        b = c*sin(tau*(x+y))
        u,v = u+a*sin(tau*x)+b,v+a*sin(tau*y)+b
    return (x-X)/T,(y-Y)/T,(x-X+u)/T,(y-Y+v)/T

def labels(x,y,z,t):
    return (int(x<w)+2*int(y<w),int(z<w)+2*int(t<w))

rng = Random(11398)
points = {}
for it in range(50000):
    p = (rng.random(),rng.random(),w+.016*(rng.random()-.5),w+.016*(rng.random()-.5))
    x,y,z,t = scores(*p,m.sin,m.tau)
    z -= p[2]/T
    t -= p[3]/T
    if min(abs(r-w) for r in [x,y,z,t]) > .00002:
        points.setdefault(labels(x,y,z,t),p)
    if len(points) == 16:
        break
assert len(points)==16
print('all 16 T=12 labels found in',it+1,'draws')
# Interval boxes. The input centers are rounded decimals, radii 10^(-7).
iv.dps=32
a,c,w = iv.mpf('0.001'),iv.mpf('0.0001'),iv.mpf('0.05')
for key,p in sorted(points.items()):
    center = [f'{r:.9f}' for r in p]
    box = [iv.mpf(t)+iv.mpf(['-1e-7','1e-7']) for t in center]
    x,y,z,t = scores(*box,iv.sin,2*iv.pi)
    z -= box[2]/T
    t -= box[3]/T
    assert all(0<r<.2 and (r<w or r>w) for r in [x,y,z,t])
    assert labels(x,y,z,t)==key
    print(key,*center)
# Referee's rotating orbit. Sliding means of lifted increments.
x,p=0.,.046896
summed=[0.]
for j in range(200000+510):
    summed.append(summed[-1]+p)
    x=(x+p)%1.
    p+=.001*m.sin(m.tau*x)
for length in (12,110,510):
    avg=[(b-a)/length for a,b in zip(summed,summed[length:])][:200001]
    changes=sum((a<.05)!=(b<.05) for a,b in zip(avg,avg[1:]))
    print(length,'minimum maximum crossings',min(avg),max(avg),changes)
