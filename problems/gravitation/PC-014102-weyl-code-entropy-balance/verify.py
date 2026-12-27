"""Small tests of the isometry, entropy gradient and rapidity identities."""
from math import sqrt,log,tanh,cosh,sinh,exp,pi
from cmath import exp as cexp

def entropy(vals):
    return -sum(x*log(x) for x in vals if x>0)

def edge(D):
    # Two matter qubits, one geometric link.  All states have diagonal
    # Schmidt matrices across the cut, so no eigensolver is needed.
    O = [sqrt(.8),sqrt(.2)]
    t = [-O[1],O[0]]
    L = [1/sqrt(2)]+[1/sqrt(2*D)]*D
    b = [-L[0]]+L[1:]
    k = sum(-log(x*x)*x*y for x,y in zip(O,t))
    g = log(D)/2
    y = k/g
    A = 1/sqrt(1+y*y)
    def state(h):
        return [[((O[i]+h*A*t[i])*L[j]-h*y*A*O[i]*b[j])/sqrt(1+h*h)
                 for j in range(D+1)] for i in range(2)]
    def stats(h):
        P = [[x*x for x in row] for row in state(h)]
        assert abs(sum(map(sum,P))-1)<1.e-12
        return [entropy(map(sum,P)), entropy(map(sum,zip(*P))),
                entropy(v for row in P for v in row)]
    h=1.e-5
    d=[(u-v)/(2*h) for u,v in zip(stats(h),stats(-h))]
    assert abs(d[0]-2*k*A)<1.e-7 and abs(d[1]+2*k*A)<1.e-7
    assert abs(d[2])<1.e-7

def rapidity():
    # Spinor overlaps and Fourier multiplier of P Q P.
    for s in [-2.,-.7,.39,1.35]:
        for t in [-1.9,-.53,.34,1.78]:
            m = 1.7
            p,q=m*sinh(s),m*sinh(t)
            den=2*sqrt(cosh(s)*cosh(t))
            vv=(exp((s+t)/2)+exp(-(s+t)/2))/den
            wv=(-exp((s-t)/2)+exp(-(s-t)/2))/den
            jac=m*sqrt(cosh(s)*cosh(t))
            assert abs(jac*vv/(p-q)-.5/sinh((s-t)/2))<1.e-11
            assert abs(jac*wv/(p-q)+.5/cosh((s+t)/2))<1.e-11
    for k in [-1.25,-.7,0,.35,1.2]:
        h=.004
        s=sum((cexp(-1j*k*(i+.5)*h)).imag/sinh((i+.5)*h/2)*h
              for i in range(20000))
        lam=.5+s/(2*pi)
        assert abs(log((1-lam)/lam)-2*pi*k)<1.e-8
    # Translated-cut kernel changes for a small boost.
    x,y,m,a,eta = .45,-.12,1.2,.7,.05
    def kernel(x,y):
        z=(x+y)/2
        return .25*tanh(z)/cosh(z)*cexp(-1j*a*m*(sinh(x)-sinh(y)))
    assert abs(kernel(x-eta,y+eta)-kernel(x,y))>1.e-4

if __name__=="__main__":
    for D in (2,3,8,64,256):
        edge(D)
    rapidity()
    print("PASS 5 direct entropy derivatives, 16 spinor pairs, 5 Fourier multipliers, tilted translated plane")
