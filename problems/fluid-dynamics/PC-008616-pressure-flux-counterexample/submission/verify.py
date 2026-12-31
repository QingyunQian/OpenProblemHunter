"""Finite Fourier checks for the pressure/transport construction. Python 3."""
from fractions import Fraction as F
from math import fsum

def add(x,y):return (x[0]+y[0],x[1]+y[1])
def dot(x,y):return x[0]*y[0]+x[1]*y[1]
def neg(x):return -x[0],-x[1]
def D(m,k,x):m[k]=m.get(k,0)+x

def test(a):
    # u_k = i U_k. For p solve the Fourier pressure Poisson equation.
    U={}
    for k,s in a:
        U[k]=(-k[1]*s,k[0]*s)
        U[neg(k)]=neg(U[k])
    Q,P={},{}
    for k,u in U.items():
        assert dot(u,k)==0
        for l,v in U.items():
            h=add(k,l)
            D(Q,h,-dot(u,v))
            if h!=(0,0):D(P,h,F(dot(h,u)*dot(h,v),dot(h,h)))
    def tr(A,s):
        return -sum(dot(u,l)*v*Q.get(neg(add(k,l)),0)*dot(add(k,l),add(k,l))**s
                    for k,u in U.items() for l,v in A.items())
    return Q[(0,0)],tr(P,0),tr(P,1),tr(Q,0)/F(2),tr(Q,1)/F(2)

a=test([((1,0),1),((0,1),2),((1,1),1)])
b=test([((1,0),1),((0,1),1),((1,1),1),((2,-1),1)])
for name,ans in (('B',a),('C',b)):
    print(name,'energy, P0, P1, A0, A1:',*ans)
E,p0,p1,a0,a1=[x+y for x,y in zip(a,b)]
assert (E,p0,p1,a0,a1)==(32,0,-F(8,5),0,-8)
print('combined coefficient ratio',p1/a1)
print('N  b0  sup bound on b  norm^2/N  mass balance error  low dissipation fraction K=floor(sqrt(N))')
for N in [8,32,128,512,2048]:
    # Positive ratios r_n=b_n/b_{n-1} for b_{M+1}=0.
    M=6*N
    v=1/N**3
    r=[0.]*(M+2)
    for n in range(M,0,-1):
        r[n]=1/(r[n+1]+2*v*(1+n*n))
    g=[1/(v+r[1])]
    for n in range(1,M+1):
        g.append(g[-1]*r[n])
    e=g[0]**2+2*fsum(x*x for x in g[1:])
    def loss(k):
        return v*(g[0]**2+2*fsum((1+n**2)*g[n]**2 for n in range(1,k+1)))
    err=abs(loss(M)-g[0])
    assert err<1e-10
    assert max(g)<2 and e<5*N
    print(N,' '.join('%.8g'%s for s in (g[0],max(g),e/N,err,loss(int(N**.5))/loss(M))))
print('Powers of m for d=m^12, G=m^(1/4)')
g=F(1,4)
base=2+5*5-12-3*g
passive=2+5-g+2*(g-7)+2*7
assert base>passive and 2+2*5==12 and 5-3*7+12-g<0
print('base leading',base,'shear upper',passive,'relative pressure rms upper',1+10-12)
