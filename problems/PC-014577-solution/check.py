# SPDX-License-Identifier: Apache-2.0
import numpy as np
def weights(m,kind,thermal):
    # Energy commutator from independent microscopic oscillator transitions.
    # thermal is T / energy of a unit momentum.
    fermion=kind=='F'
    start=.5 if fermion else 1.
    x=np.arange(start,300.,1.)
    def n(z):
        if thermal==0:return 0.*z
        return 1./(np.exp(z/thermal)+(1 if fermion else -1))
    if fermion:
        p=x[x<.5*m]
        pair=np.sum((m/2-p)**2*(1-n(p)-n(m-p)))
        move=np.sum((x+.5*m)**2*(n(x)-n(x+m)))
        c=.5
    else:
        p=x[x<m]
        pair=.5*np.sum(p*(m-p)*(1+n(p)+n(m-p))
        )
        move=np.sum(x*(x+m)*(n(x)-n(x+m)))
        c=1.
    L=np.sum(x*n(x))
    expected=m*(m*m-1)*c/12+2*m*L
    assert abs(pair+move-expected)<1.e-10
    return pair+move
def infer(kinds,temp):
    pts=[]
    for m in (2,3,4):
        q=0.17+.08j*m
        h=0.
        for i,kind in enumerate(kinds):
            speed=(.60,.35)[i]
            energy=speed*m
            h+=speed**2*weights(m,kind,temp/speed)/energy**2
        # Add removable complex current admixture at the charge frequency.
        d=m/(.6*m)**2
        A=np.array([[h+d*abs(q)**2,d*q],[d*q.conjugate(),d]])
        clean=(A[0,0]-abs(A[0,1])**2/A[1,1]).real
        pts.append(m*clean)
    c=12*(pts[2]-pts[0])/(4**2-2**2)
    assert abs(pts[1]-(pts[0]+5*c/12))<1.e-10
    print(kinds,temp,'m times moment',*(f'{v:.7f}' for v in pts),'inferred c',round(c,6))
for temp in (0.,.42):
    for modes in ('B','BF','BB'):
        infer(modes,temp)
for y in (6,7,8,9,11,13):
    P=2*(36+y-1)
    level=2*np.pi*.35/P
    emax=4*2*np.pi*.60/P
    print('width',y,'perimeter',P,'unit, lowest probe, highest probe',*(f'{a:.6f}' for a in [level,level*2,emax]))
    for xi in (1.4,2.):
        gap=.4*np.exp(-(y-1)/xi)
        print('xi',xi,'mass/unit',f'{gap/level:.5f}','pass',gap<.1*level)
P=92
m=4
nu=2*np.pi*m*.35/P*500
W=(m-1/m)/24
g=.015
duration=.10
p=(2*np.pi*nu*duration*g)**2*W
print('neutral frequency Hz, transition probability, binomial stderr at 4000 shots',*(f'{x:.6g}' for x in [nu,p,np.sqrt(p*(1-p)/4000)]))

# Conditional tomographic cost. One independent block has an onsite image
# and four images measuring disjoint bond sets. Energies are in J.
from math import erfc,sqrt,ceil
Bmat=np.array([[1.,0.,0.,0.],[0.,1.,0.,0.],
               [-.5,-.5,.5,0.],[.5,.5,0.,-.5]])
ratio=.2+.1j
d=.25
ell=.25
gW=np.array([1.,abs(ratio)**2,-2*ratio.real,-2*ratio.imag])
T=np.array([[0,1,0,0],[0,-ratio.real,1,0],[0,-ratio.imag,0,1]])
cweights=np.array([-2.,0.,4.])
testweights=np.array([-2.,3.,0.])-5/12*cweights
def schur(a):return a[0]-np.dot(a[2:],a[2:])/a[1]
def four(A):
    rays=np.array([[1,0],[0,1],[1,1],[1,1j]])
    return np.array([(z.conj() @ A @ z).real for z in rays])
freq=[]
mom=[]
maxp=0.
for m in (2,3,4):
    omega=2*np.pi*m*np.array([.60,.35])/P
    freq.append(omega)
    time=P/(m*.05)
    assert np.max(abs(omega*time/(2*np.pi)-[12,7]))<1.e-12
    assert abs((omega[0]/(2*np.sqrt(m)))**2*m/omega[0]**2-d)<1.e-12
    wc=(m-1/m)/12
    wn=wc/2
    A=np.array([[wc+d*abs(ratio)**2,d*ratio],[d*ratio.conjugate(),d]])
    neutral=np.diag([wn,0.])
    # An isolated resonance deposits ell^2 * omega * signed weight.
    # Its phase-averaged final quadrature is ell * omega * signed weight.
    maxp=max(maxp,ell**2*np.max([four(A),four(neutral)]))
    a=Bmat @ (four(A)+four(neutral))
    assert np.allclose(a,[wc+wn+d*abs(ratio)**2,d,d*ratio.real,d*ratio.imag])
    perturb=np.array([.001,-.002,.003,-.004])
    remainder=-(np.linalg.norm((T @ perturb)[1:])**2)/(d+perturb[1])
    assert abs(schur(a+perturb)-schur(a)-gW @ perturb-remainder)<1.e-14
    mom.append(schur(a))
    print('m pulse_ms omega_c omega_n and W',m,*(f'{x:.7g}' for x in
          [time*1000/(2*np.pi*500),*omega,schur(a)]))
assert abs(cweights @ mom-1.5)<1.e-12 and abs(testweights @ mom)<1.e-12
print('largest design transition probability',maxp)
# Check quadrature phase cancellation including a reverse matrix element.
th=np.arange(4)*np.pi/2
O=np.array([[0.,.4+.7j],[.8-.15j,0.]])
psi=np.array([1.,0.])
delta=[]
for angle in th:
    z=np.exp(1j*angle)*O
    quad=(z-z.conj().T)/(2j)
    change=-1j*np.array([0.,z[1,0]])
    delta.append(2*np.real(psi.conj() @ quad @ change))
assert abs(np.mean(delta)-abs(O[1,0])**2)<1.e-14
print('phase-averaged first-order quadrature',np.mean(delta))
# Simultaneous Gaussian bound via two linear contrasts and 9 nuisance rows.
risk=2*erfc(2.58/sqrt(2))+9*erfc(3/sqrt(2))
assert risk<.05
print('Gaussian union-bound failure probability at most',risk)
def design(p):
    covs=[]
    for omega in freq:
        V=np.zeros((4,4))
        for om in omega:
            # 16 driven rows, one shared no-drive. Four global phases
            # are averaged within a row. Unit block SD, n=1 variance units.
            R=np.zeros((4,16))
            for j in range(4):
                R[j,4*j:4*j+4]=np.array([-1.,1.,2*2**(p/2),-2*2**(p/2)])/(ell**p*om)
            # Unit shared baseline covariance drops out, not counted as iid.
            assert np.allclose(R @ np.ones(16),0)
            cov=R @ (np.eye(16)+np.ones((16,16))) @ R.T
            theory=2*(1+4*2**p)/((ell**p*om)**2)
            assert np.allclose(cov,theory*np.eye(4))
            V+=Bmat @ cov @ Bmat.T
        covs.append(V)
    linear=np.array([gW @ V @ gW for V in covs])
    nuisance=np.array([np.sqrt(np.diag(T @ V @ T.T)) for V in covs])
    def bound(scale,w):
        u=3*scale*nuisance
        if np.max(u[:,0])>=d:return np.inf
        rem=(u[:,1]**2+u[:,2]**2)/(d-u[:,0])
        return 2.58*scale*np.sqrt((w*w) @ linear)+abs(w) @ rem
    lo,hi=0.,1.
    for _ in range(100):
        mid=.5*(lo+hi)
        if bound(mid,cweights)+.05<.25:lo=mid
        else:hi=mid
    print('method',('quadrature' if p==1 else 'energy'),
          'linear c SE coefficient',f'{np.sqrt((cweights*cweights) @ linear):.7g}',
          'upper scale sigma/J/sqrt(n)',f'{lo:.8g}',
          'block SD at n=4000',f'{lo*sqrt(4000):.7g}')
    for sd in (.1,1.):
        # Round UP to balanced phase groups with 5 percent sample margin.
        n=4*ceil(1.05*(sd/lo)**2/4)
        scale=sd/sqrt(n)
        cwidth=bound(scale,cweights)+.05
        assert cwidth<.25
        print('block SD, n, preparations, c half-width incl .05, consistency half-width stat',
               sd,n,3*2*17*5*n,f'{cwidth:.7f}',f'{bound(scale,testweights):.7f}')
for method in (1,2):design(method)

# Optional resolved neutral line with calibrated reverse preparation.
# Window fit, charge leakage and gain errors are outside statistical widths.
from math import log
gain=.9
base=.02
peak=.6
pmax=.14
assert base+gain*peak**2*.3125 < pmax
def bbound(w,n):
    # Entries for forward and reverse at two amplitudes, shared baseline cancels.
    c=np.outer(w,[-1.,1.,4.,-4.])/(peak**2*gain)
    v=pmax*(1-pmax)*np.sum(c*c)
    R=np.max(abs(c))
    u=log(80)  # two simultaneous two-sided Bernstein bounds, 95% in total
    return sqrt(2*v*u/n)+R*u/(3*n)
N=180000
for w in (cweights,testweights):
    print('reverse-ramp neutral contrast',w,'Bernstein width',bbound(w,N))
print('neutral return n, preparations',N,15*N)
assert bbound(cweights,N)+.05<.25
for k in (0.,.5,1.):
    Wn=np.array([(m-1/m)*k/12 for m in (2,3,4)])
    y=base+gain*peak**2*Wn
    assert np.all(y<=pmax)
    assert abs(cweights @ ((y-base)/(gain*peak**2))-k)<1.e-12
    print('neutral c',k,'leading forward mismatch probabilities',y)
