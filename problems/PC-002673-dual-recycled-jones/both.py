"""Regression for one shared coating motion on the two faces."""
from verify import *

if not __debug__: raise SystemExit("enable assertions")
P=Plant(3,"both")
N=P.N
f,h,ap,power=P.linear(0)
for j in range(2):
    dz=np.eye(6)[2+j]
    t=2.e-6
    plus=P.optics(t*dz,P.X)
    minus=P.optics(-t*dz,P.X)
    D=(plus[0]-minus[0])/(2*t)
    assert np.linalg.norm(D-D.T)<1.e-9
    assert np.linalg.norm(P.S.conj().T@D+D.conj().T@P.S)<1.e-8
    assert np.array_equal(plus[1],minus[1])
    # Direct analytic four-block derivative with the substrate held fixed.
    a,b=(P.x,P.y) if j==0 else (P.y,-P.x)
    th=-.44+.67*j+.13*a
    U=J(1.27-.51*j+.33*a+.14*b,.66+.64*j+.17*b)
    C=J((.33-.57*j+.052*b+.022*a)/2,th)
    F=J((.18-.02*j+.03*b)/2,th)
    H=J(np.pi+0*a,th)-np.cos(np.pi/2)*P.eye
    G=(np.tile(1+.25*a,2)[:,None]/4)*H
    L=F@U
    dL=.6*G@L
    dC=G@C
    dV=-np.sqrt(1-T[j])*(dL.T@L+L.T@dL)
    dA=np.sqrt(1-T[j])*(dC.T@C+C.T@dC)
    dB=np.sqrt(T[j])*(dL.T@C+L.T@dC)
    inds=np.arange(j*P.d,(j+1)*P.d)
    ab=np.r_[inds,N+inds]
    expected=np.block([[dV,dB],[dB.T,dA]])
    err=np.linalg.norm(D[np.ix_(ab,ab)]-expected)
    assert err<1.e-8 and min(map(np.linalg.norm,(dV,dA,dB)))>1.e-3
    def observable(maps):
        u,b,v,a,e,o=P.carrier(*maps)
        def pw(x):return np.array([np.linalg.norm(z)**2 for z in np.split(x,2)])
        return np.r_[np.angle((P.g@o[P.d:])/(P.g@P.s[-1][P.d:])),
                     (pw(u)+pw(v)-pw(a)-pw(b))/c,2*pw(e)/c]
    num=(observable(plus)-observable(minus))/(2*t)
    lin=np.r_[h[2+j],f[:,2+j]]
    for sl in [slice(1),slice(1,5)]:
        assert np.linalg.norm((num-lin)[sl]) < 3.e-6*np.linalg.norm(lin[sl])
    print("arm",j,"derivative error",err,"norms",*[np.linalg.norm(x) for x in (dV,dA,dB)])
for u,v in zip(P.linear(77),P.linear(77,True)):
    assert np.linalg.norm(u-v)<1.e-8*np.linalg.norm(u)
print("two-sided DC, sideband echo, reciprocity and unitary tangent passed")
print("100 Hz coupled example",P.result(100))
