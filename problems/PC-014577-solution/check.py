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
# Finite precision for two-momentum estimator from independently read moments.
for err in (.010,.015,.020):
    print('moment error, c stderr',err,'%.6f'%(err*np.sqrt(20.)))
