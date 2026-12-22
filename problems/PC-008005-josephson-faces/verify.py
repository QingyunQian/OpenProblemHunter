"""Angular quadrature versus independent Fourier contraction and SQUID checks."""
import cmath
from math import sin,cos,pi,sqrt,degrees
import numpy as np

def angular(theta,eta,z,v,q=.2): # quadrature of individual band projectors
    phi = np.arange(256)*2*pi/256
    x,y = sin(theta)+v[0],cos(theta)+v[1]
    a = (1+eta)*(x*np.cos(phi)+y*np.sin(phi))**2
    b = (1-eta)*(y*np.cos(phi)-x*np.sin(phi))**2
    k = 1+.8*np.cos(2*(phi-theta))+.15*np.cos(4*(phi-theta))
    s = 1+q*np.cos(4*phi)+.65j*np.sin(2*phi)
    d = np.cos(2*phi)+.65j*np.sin(4*phi)
    return np.array([np.mean(k*(a+b-z)*gap) for gap in (s,d)])

def analytic(theta,eta,z,v): # Fourier moments
    x,y=sin(theta)+v[0],cos(theta)+v[1]
    def k(n):
        return {0:1,2:.4,4:.075}.get(abs(n),0)*cmath.exp(1j*n*theta)
    def moment(n):
        return ((x*x+y*y-z)*k(n)
                +eta*(x*x-y*y)*(k(n+2)+k(n-2))/2
                +eta*x*y*(k(n+2)-k(n-2))/1j)
    s=moment(0).real+.2*moment(4).real+.65j*moment(2).imag
    d=moment(2).real+.65j*moment(4).imag
    return np.array([s,d])

def phase(z):
    return "null" if abs(z)<1e-10 else "%.5f"%degrees(cmath.phase(z))

eta,z=.14,1.2025
cases=[("matched",(0.,0.)),("fixed",(0.,.45)),("tilted",(.08,.45))]
for tag,v in cases:
    def J(t):
        return analytic(t,eta,z,v)
    print(tag,"theta, S and D first harmonics, opposite shifts (degrees)")
    for deg in range(0,360):
        t=deg*pi/180
        j=J(t)
        assert np.max(abs(angular(t,eta,z,v)-j))<2e-14
        assert np.max(abs(J(t+pi)-analytic(t,eta,z,(-v[0],-v[1]))))<2e-14
        # Diagonal reflection sends t to pi/2-t and exchanges mixing components.
        assert np.max(abs(analytic(pi/2-t,eta,z,v[::-1])-np.array([1,-1])*j))<2e-14
        if tag=="matched":
            assert np.max(abs(J(t+pi/2)-np.array([1,-1])*j.conj()))<2e-14
        if deg in [0,15,30,45,60,75,90]:
            print(deg,*["%+.6f%+.6fi"%(u.real,u.imag) for u in j],
                  *(phase(a*b.conjugate()) for a,b in zip(J(t+pi),j)))
    if tag=="matched":
        assert abs(J(pi/4)[1])<1e-13 and abs(J(pi/4)[0])>.01
    if tag=="fixed":
        for a,b in zip(J(0),J(pi)):
            assert abs(a.imag)+abs(b.imag)<1e-13 and a.real*b.real<0
            Ic = np.abs(a+b*np.exp(2j*pi*np.arange(401)/400))
            assert Ic.argmax()==200 and min(Ic)<.35*max(Ic)
            print("equal areas I(0)/I(half) %.7f, area ratio for null %.7f"%
                  (abs(a+b)/abs(a-b),abs(a/b)))
print("angular harmonics, reflection, rotation and interference checks passed")

# Real axial signs throughout a contact box. The bounds use exact endpoints.
from fractions import Fraction as F
for label,A,B in [('S-nodal',F(109,100),F(16,25)),('D',F(2,5),F(43,80))]:
    C=A-B*F(14,100)
    assert C>0
    lo=C*F(14,10)**2-A*F(123,100)
    hi=C*F(6,10)**2-A*F(117,100)
    assert lo>0>hi
    print(label,"forward minimum, backward maximum",lo,hi)
    for z1 in (1.17,1.20,1.23):
        for v1 in (.4,.45,.5):
            for t,sgn in [(0,1),(pi,-1)]:
                J=angular(t,.14,z1,(0,v1),1.2)[int(label=='D')]
                assert abs(J-(float(C)*(sgn+v1)**2-float(A)*z1))<2e-14
                assert sgn*J.real>0
# C2z signs for fixed-axis scalar-to-t2g transfer and the two ISB terms.
U=np.diag([-1,-1,1])
for k in (0.,.3,1.,pi):
    t=np.array([.5,.05,.5])-.4*cos(k)
    assert np.allclose(U@t,[-t[0],-t[1],t[2]])
    for a in (0,1):
        T=np.zeros((3,3),complex)
        T[a,2]=1j
        T[2,a]=-1j
        assert np.allclose(U@T@U,-T)
        assert np.allclose(U@(sin(-k)*T)@U,sin(k)*T)
print("rotated hopping and odd form factor checks passed")
