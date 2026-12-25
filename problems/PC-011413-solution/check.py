# SPDX-License-Identifier: Apache-2.0
import sympy as sy
import numpy as np
from scipy.linalg import solve_banded

def closed(k):
    y=sy.Symbol('y')
    A=1/(2*y-2-k)
    J=2*(1-y*y)*A**2
    B=(A*(1-y)-J*(1+2*y))/(2*(4*y*y-4-k))
    f=B*(J*(1+2*y)+A*y)/4+J*(-A**2/8+3*A/16)-4*(1-y**2)*A**4*(3*y+2*y*y+1)/16
    # Partial fractions at y=(2+k)/2 and the quadratic pair.
    a=sy.Symbol('a')
    total=rest=sy.Integer(0)
    for j in range(1,5):
        coef=-2*sy.residue(f*(k+2-2*y)**(j-1),y,sy.Rational(k+2,2))
        rest+=coef/(k+2-2*y)**j
        total+=coef*(-1)**(j-1)/sy.factorial(j-1)*sy.diff(sy.sign(k+2)/sy.sqrt(a**2-4),a,j-1).subs(a,k+2)
    q=sy.cancel((f-rest)*(k+4-4*y**2))
    assert sy.degree(q,y)<=1
    total+=q.subs(y,0)*sy.sign(k+2)/sy.sqrt(k*(k+4))
    exact=sy.simplify(total)
    print('k',k,sy.apart(f,y),'mean',exact)
    return float(exact)

def shoot(u,v,k,e,N):
    # Solve the original recurrence with x[-N-1]=x[N+1]=0.
    # Hold u[0] and u[1]-u[0]=v fixed. No time-reversal shortcut.
    x=np.zeros((2*N+1,u.size))
    a=np.empty_like(x)
    D=np.ones((3,len(x)))
    D[1,:]=-(2+k)
    for it in range(35):
        a[N]=u
        a[N+1]=u+v
        for j in range(N+1,2*N):
            a[j+1]=2*a[j]-a[j-1]+e*np.sin(a[j]+x[j])
        for j in range(N,0,-1):
            a[j-1]=2*a[j]-a[j+1]+e*np.sin(a[j]+x[j])
        y=solve_banded((1,1),D,k*(np.sin(x)-x)+e*np.sin(a+x))
        if np.max(abs(y[N:N+2]-x[N:N+2]))<2.e-16:
            return y[N],y[N+1]-y[N]
        x=y
    raise RuntimeError('iteration limit')

def test(k,xi,N=18,n=48):
    g=2*np.pi*np.arange(n)/n
    u,v=np.meshgrid(g,g)
    u,v=u.ravel(),v.ravel()
    e=xi*np.sign(k)
    x,p=shoot(u,v,k,e,N)
    xpast,ppast=shoot(u-v,v,k,e,N)
    xt=xpast+ppast
    pt=ppast+k*np.sin(xt)+e*np.sin(u+xt)
    return .5*np.mean((x-xt)*(p+pt))/xi**4

for k in (8,-8):
    c=closed(k)
    assert abs(c-(-769*np.sqrt(6)/9732096 if k==8 else 31*np.sqrt(2)/163840))<1.e-18
    for xi in [.08,.04,.02,.01]:
        y=test(k,xi)
        z=test(k,xi,25,72)
        print('xi %.2g direct %.10f exact limit %.10f'%(xi,z,c))
        assert abs(z-y)<5e-10 and abs(z-c)<.005*xi**2
    assert abs(z/c-1)<.0005
