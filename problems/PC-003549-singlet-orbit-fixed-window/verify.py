if not __debug__:
    raise SystemExit("Enable assertions")
from math import sqrt,sin,cos,cosh,sinh,tanh,pi,comb,exp
from itertools import product
from fractions import Fraction as F
def spin(n):
    s=n/2
    v={(k,n-k):(-1)**k/sqrt(n+1) for k in range(n+1)}
    def act(v,i,op):
        out={}
        for site,u in v.items():
            k=site[i]
            for j,c in [(k-1,sqrt(k*(n-k+1))*(1 if op=='x' else -1j)/2),
                        (k+1,sqrt((k+1)*(n-k))*(1 if op=='x' else 1j)/2),
                        (k,s-k)]:
                if (j==k)!=(op=='z') or not c:continue
                key=(j,site[1])if i==0 else (site[0],j)
                out[key]=out.get(key,0)+u*c
        return out
    def check(a,b,z=1):
        assert max([0]+[abs(a.get(t,0)+z*b.get(t,0))for t in set(a)|set(b)])<1.e-12
    for g in 'xyz':check(act(v,0,g),act(v,1,g))
    check(act(act(v,0,'x'),0,'x'),act(act(v,1,'x'),1,'x'),-1)
    def ket(t,p):
        return [sqrt(comb(n,k))*cos(t/2)**(n-k)*(sin(t/2)*expj(p))**k for k in range(n+1)]
    def expj(p):return cos(p)+1j*sin(p)
    for t,p,u,q in [(.87,.42,1.71,3.45),(.3,0,pi-.3,pi),(1,1,2,4)]:
        a,b=ket(t,p),ket(u,q)
        p0=abs(sum(a[k]*b[l]*z for (k,l),z in v.items()))**2
        test=((1-cos(t)*cos(u)-sin(t)*sin(u)*cos(p-q))/2)**n/(n+1)
        assert abs(p0-test)<2.e-14
    return n
for n in range(2,22):spin(n)
print('20 spin representations and 60 coherent overlaps')
for n in (2,3,4):
    B=2*n*(n+1)+2
    terms=[(-1)**i*(1+F(1,B**i))for i in range(1,7)]
    for js in product(range(n+1),repeat=len(terms)):
        if any(js):assert sum(t*j*(j+1)for j,t in zip(js,terms))
print('6 dimer penalty tests for twice-spin 2, 3, 4')
for t in (-1.2,-.42,0,.2,1.43):
    x=1/cosh(t)
    y=x*tanh(t)
    z=1-x*x
    assert abs(x*x+y*y+z*z-1)<1.e-14
    assert abs(x*(1-2*z)-x*(1-2*tanh(t)**2))<1.e-14
    assert abs(2*x*y-2*x*x*tanh(t))<1.e-14
h=.002
v=h*sum(cos(h*j)/cosh(h*j)**2 for j in range(-11000,11001))
assert abs(v-pi/sinh(pi/2))<2.e-13
print('Melnikov amplitude %.9f'%v)
# Variational flow in (x,-y), using a fourth order Runge-Kutta integrator.
def column(x,y,eps):
    step=2*pi/4000
    def rate(t,u):
        return ((1+eps*cos(t))*u[1],(1-eps*cos(t))*u[0])
    def move(u,v,c):return [a+c*b for a,b in zip(u,v)]
    u=[x,y]
    for j in range(4000):
        t=j*step
        a=rate(t,u)
        b=rate(t+step/2,move(u,a,step/2))
        c=rate(t+step/2,move(u,b,step/2))
        d=rate(t+step,move(u,c,step))
        u=move(u,[w+2*v+2*r+q for w,v,r,q in zip(a,b,c,d)],step/6)
    return u
for e in (0,.01,.15):
    a,c=column(1,0,e)
    b,d=column(0,1,e)
    assert abs(a*d-b*c-1)<1.e-7
    mu=((a+d)+sqrt((a+d)**2-4))/2
    assert mu>=exp((1-e)*2*pi)-1.e-8
    print('epsilon %.2f  multiplier %.5f'%(e,mu))
