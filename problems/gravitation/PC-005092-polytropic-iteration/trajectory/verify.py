"""Newtonian limit diagnostics only, on the unit interval."""
from math import fsum, sqrt

def check(k,ell,N):
    n=k+ell+1.5
    x=[(i+.5)/N for i in range(N)]
    w=[z**(2+2*ell)/N for z in x]
    def green(m):
        total=fsum(m)
        left=0.
        tail=[0.]*N
        for j in range(N-2,-1,-1):
            tail[j]=tail[j+1]+m[j+1]/x[j+1]
        y=[]
        for j,t in enumerate(m):
            left+=t
            y.append(left/x[j]+tail[j]-total)
        return y
    def map_u(u):
        a=[v*max(z,0.)**n for z,v in zip(u,w)]
        s=fsum(a)
        return green([v/s for v in a])
    u=[1-z*z for z in x]
    for _ in range(250):
        v=map_u(u)
        if max(abs(t-z) for t,z in zip(u,v))<1e-12:
            break
        u=v
    assert max(abs(t-z) for t,z in zip(u,map_u(u)))<2e-11
    mass=fsum(t*z**n for t,z in zip(w,u))
    def deriv(h):
        a=[n*t*z**(n-1)*y/mass for t,z,y in zip(w,u,h)]
        g=green(a)
        b=fsum(a)
        return [t-b*z for t,z in zip(g,u)]
    assert max(map(abs,deriv(u)))<1e-9
    h=[1-z for z in x]
    d=deriv(h)
    p,m=[map_u([z+e*t for z,t in zip(u,h)]) for e in [1e-4,-1e-4]]
    err=max(abs((a-b)/2e-4-c) for a,b,c in zip(p,m,d))
    assert err<1e-6
    for _ in range(55):
        h=deriv(h)
        f=max(map(abs,h))
        h=[t/f for t in h]
    assert 0<f<1
    print(k,ell,N,"%.6f %.6f %.3g"%(u[0],f,err))
print("k ell cells central_u power_ratio derivative_error")
for k,ell in [(1.2,0),(1.5,0),(1.5,1),(2,1)]:
    for N in (200,600):
        check(k,ell,N)
