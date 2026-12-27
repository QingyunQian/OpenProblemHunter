# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.integrate import quad
p=(1+np.sqrt(5))/2
e=.75
rho=e/p
t0=4*rho/np.sqrt(5)
b=.7

def phi(x):
    return (1+10*(x-t0))*np.maximum(1-(np.maximum(abs(x-t0)-.04,0)/.04)**2,0)**2

def diag(y):
    return y**2
def hop(y):
    z=1-e+(p-1)*y
    return 2*b*b/p*y*z*(y-z)

def limit(f,tau):
    return quad(lambda y:phi(t0+rho*tau*(f(y+.25)-f(y))),0,rho-.25,epsabs=1e-12)[0]/rho

def statistic(E,N):
    W=np.sqrt(N)/3
    x=np.sort(E[abs(E-e*N)<W])
    a=np.sqrt(315/256)*np.maximum(1-((x-e*N)/W)**2,0)**2
    s=0.
    for k in range(1,len(x)):
        t=(x[k:]-x[:-k])*rho*N
        if t.min()>t0+.08: break
        s+=np.sum(a[k:]*a[:-k]*phi(t))
    return s/(rho*N*W)

def run(N):
    E=[[] for _ in range(5)]
    for x in range(N+1):
        for c in range(min(2,N-x+1)):
            y=np.arange(c,N-x+1,2,dtype=float)
            z=N-x-y
            d=x+p*y
            v=y*(y-1)/N
            d2=b*b/(2*p*N*N)*(y*(y-1)*(z+1)*(z+2)-z*(z-1)*(y+1)*(y+2))
            h=b*np.sqrt((y+1)*(y+2)*z*(z-1))/N
            g=.15/N**2
            a=.4/N
            F=[d,d+g*v,eigvalsh_tridiagonal(d+g*v,g*h[:-1],lapack_driver='sterf'),
                d+a*a*d2,eigvalsh_tridiagonal(d,a*h[:-1],lapack_driver='sterf')]
            for i,ar in enumerate(F): E[i].append(ar)
    E=[np.concatenate(l) for l in E]
    vals=[statistic(ar,N) for ar in E]
    delta=[rho*N*np.max(abs(np.sort(E[i])-np.sort(E[i+1]))) for i in (1,3)]
    print(N,*('%.9f'%v for v in vals),'maximum unfolded level errors',*('%.3g'%v for v in delta))
    return vals

L=np.array([limit(diag,0.),limit(diag,.15),limit(hop,.16)])
print('limits 0, first, second',*('%.9f'%v for v in L))
print('N free first exact1 second exact2')
for N in (52,136,356):
    x=run(N)
assert np.max(abs(np.array(x)[[0,2,4]]-L))<.01
assert np.max(abs(np.array(x)[[2,4]]-x[0]-L[1:]+L[0]))<.001
assert abs(x[1]-x[2])<1e-4 and abs(x[3]-x[4])<1e-4

# A four-mode test with no subsequence and both signs of every gap.
def general(N,level=.84,tau=2.):
    t=2**(1/3)
    rho=level**2/4
    W=np.sqrt(N)/3
    u=rho*N*N
    def test(g):
        return np.maximum(0.,1-(g/2.5)**2)**2
    # Sorted exact spectrum in the window, with a margin for shifts.
    rows=[]
    for j in range(N+1):
        for k in range(N+1-j):
            e=t*j+t*t*k
            b=np.arange(max(0,int(level*N-W-e-1)),min(N-j-k+1,int(level*N+W-e+2)))
            if len(b):
                h=b+e
                rows.append(np.stack([h,h+tau*k*(k-1)/N**4]))
    def exact(h):
        h=np.sort(h[abs(h-level*N)<W])
        v=np.sqrt(315/256)*(1-((h-level*N)/W)**2)**2
        s=0.
        for i in range(1,len(h)):
            g=u*(h[i:]-h[:-i])
            if g.min()>2.5:break
            s+=2*((v[i:]*v[:-i])@test(g))
        return s/(W*u)
    target=np.array([exact(x) for x in np.concatenate(rows,axis=1)])
    # The coarea calculation sums no occupation pairs.
    a=np.arange(-N,N+1)
    j,k=np.meshgrid(a,a)
    q2=-np.rint(t*j+t*t*k).astype(int)
    q1=-q2-j-k
    v=u*(q2+t*j+t*t*k)
    keep=(abs(v)<=2.5+rho*abs(tau))&((j!=0)|(k!=0))
    assert u>2*(2.5+rho*abs(tau))
    out=np.zeros(2)
    centered=np.zeros(2)
    nodes,weights=np.polynomial.legendre.leggauss(24)
    count=0
    def contribution(c,m,lo,g,k):
        def integrand(z,coef):
            b=lo-t*t*z
            # u_2=b-t u_3,  u_2+u_3+z <= m.
            length=max(0.,b/t-max(0.,(b+z-m)/(t-1)))
            shift=rho*coef*((z+c[3]+k/N)**2-(z+c[3])**2)
            return length*test(g+shift)/rho
        stop=lo/t**2
        pts=[z for z in [(lo-m)/(t*t-1),(lo-t*m)/(t*t-t)] if 0<z<stop]
        return np.array([quad(integrand,0,stop,args=(coef,),points=pts,epsabs=1.e-11)[0] for coef in (0.,tau)])
    for x,y,l,h,g in zip(*(f[keep] for f in (q1,q2,j,k,v))):
        c=np.maximum(0.,-np.array([x,y,l,h])/N)
        m=1-c.sum()
        lo=level-c[1]-t*c[2]-t*t*c[3]
        if 0<lo<m*t*t:
            out+=contribution(c,m,lo,g,h)
            count+=1
        # Centered-cell variant, including the finite free window.
        c-=.5/N
        m=1-c.sum()
        for a0,wt in zip(nodes,weights):
            lo=level+W*a0/N-c[1]-t*c[2]-t*t*c[3]
            if 0<lo<m*t*t:
                centered+=wt*(1-a0*a0)**4*(315/256)*contribution(c,m,lo,g,h)
    print('centered free/interacting',*('%.8f'%v for v in centered))
    print('N',N,'transfers',count,'exact, slice and change error',*('%.8f'%v for v in [*target,*out,*(np.diff(target-out))]))
    assert abs(np.diff(target-out)[0])<.002
    return max(abs(target-out))
for N in (32,55,81,114,160,211):
    err=general(N)
