"""Two-band triangular vector-potential pulse. All contour averages divided by 2 pi."""
import numpy as np
from numpy.polynomial.legendre import leggauss

p = np.pi
D,B,h = 31,24,.46
orders = np.arange(16,85,2)

def dip(k):
    return 1+h*np.cos(k)

def gap(k):
    return D-B*np.cos(2*k)

def G(k):
    return D*k-.5*B*np.sin(2*k)

def direct(m):
    k = 2*p*np.arange(m)[None,:]/m
    acc = np.zeros((1,m),complex)
    ans = np.zeros(len(orders),complex)
    for sign in [1,-1]:
        t = 2*p*(np.arange(m+1)/m-(sign==1))
        q = k+sign*t[:,None]
        action = sign*(G(q)-G(k))
        a = sign*dip(q)*np.exp(-1j*action)
        integ = np.vstack([np.zeros((1,m)),np.cumsum((a[1:]+a[:-1])/(2*m),axis=0)])
        current = np.mean(gap(q)*dip(q)*np.real(np.exp(1j*action)*(acc+integ)),axis=1)
        current[[0,-1]] *= .5
        ans += np.exp(-1j*orders[:,None]*t)@current/m
        acc += integ[[-1],:]
    return ans

def arcs(a,b,amp,rule):
    # phase a z + b sin(2z)/2
    if abs(a)==abs(b):
        raise ValueError("coalescence")
    if abs(a)>abs(b):
        first = 0 if a*b<0 else p/2
        roots = np.array([first,first+p])
        shift = .5*np.sign(a)*np.arccosh(abs(a/b))
        def deform(t):
            return t+1j*shift, np.ones_like(t)
    else:
        alpha = .5*np.arccos(-a/b)
        roots = np.array([alpha,p-alpha,p+alpha,2*p-alpha])
        def deform(t):
            return t+1j*(a+b*np.cos(2*t))/(2*abs(b)),1-1j*np.sign(b)*np.sin(2*t)
    def value(z):
        return amp(z)*np.exp(1j*(a*z+.5*b*np.sin(2*z)))
    if rule is None:
        z,_ = deform(roots)
        return value(z)/np.sqrt(2*p*(-1j)*(-2*b*np.sin(2*z)))
    u,w = rule
    mids = (roots+np.r_[roots[1:],roots[0]+2*p])/2
    edges = np.r_[mids[-1]-2*p,mids]
    result = []
    for lo,root,hi in zip(edges,roots,edges[1:]):
        integral = 0.
        for c,d in [(lo,root),(root,hi)]:
            z,j = deform((c+d)/2+(d-c)*u/2)
            integral += (d-c)*np.sum(w*value(z)*j)/(4*p)
        result.append(integral)
    return np.array(result)

def spectrum(rule):
    x = arcs(-D,B,dip,rule)
    def term(n):
        y = arcs(n-D,B,lambda z: gap(z)*dip(z),rule)
        k = arcs(2*D-n,-2*B,lambda z: 1.,rule)
        return y.sum()*k.sum()
    branches = [(x*term(n)+np.conj(x*term(-n)))/2 for n in orders]
    return np.array(branches)

def relative(x,y):
    return np.linalg.norm(x-y)/np.linalg.norm(y)

def run():
    ref = direct(512)
    refined = direct(768)
    y = spectrum(leggauss(48))
    arc = y.sum(1)
    leading = spectrum(None).sum(1)
    if max(relative(ref,refined),relative(arc,refined),
           relative(spectrum(leggauss(64)).sum(1),refined))>1.e-9:
        raise ArithmeticError("amplitude comparison")
    print("35 lines, direct 512/768 and contour 48/64 relative amplitude norm error < 1e-9")
    print("relative amplitude norm errors: Gaussian, valley 0 only, valley pi only")
    print(*(format(relative(a,refined),'.5f') for a in (leading,y[:,0],y[:,1])))
    print("relative intensity norm errors: Gaussian, incoherent")
    print(*(format(relative(a,abs(refined)**2),'.5f') for a in
            (abs(leading)**2,(abs(y)**2).sum(1))))
    print("n direct_power contour_power Gaussian_power")
    for n,a,b,c in zip(orders,refined,arc,leading):
        print(n,*(format(abs(x)**2,'.5e') for x in (a,b,c)))

if __name__=="__main__":
    run()
