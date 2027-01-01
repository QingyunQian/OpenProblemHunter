"""Integrate the two groups of a 50-cell test after the hardening maximum."""
from math import log, exp
f,c,G,R,delta,defect=.02,9.,10.,.01,1e-6,1e-6

def drive(q):
    y=1.
    for _ in range(7):
        y -= (y-1+exp(-y)-q)/(1-exp(-y))
    return y
# Before the peak under imposed rate, m=GR/(G+2)*(1-exp(-1.2*t)).
v0=G*R/(G+2)
y=drive(1.2/v0)
for mode in ['stress','rate']:
    fixed=mode=='stress'
    vinit=delta/10 if fixed else v0*(1-exp(-y))
    print(mode, 'time to e=1 after initial yield', 5*log((2+delta)/delta) if fixed else y/1.2)
    for h in [.002,.001]:
        def slope(X):
            x,z,s=X
            A=s-1-max(0.,2-(2+defect)*x)
            B=s-1-max(0.,2-2*z)
            m=(f*A+(1-f)*B)/(1+c)
            if B<c*m:
                m=f*max(A,0.)/(1+c*f)
            u,v=max(0.,A-c*m),max(0.,B-c*m)
            assert abs(m-f*u-(1-f)*v)<1e-12
            return u,v,0. if fixed else G*(R-m)
        def plus(x,k,w):
            return tuple(a+w*b for a,b in zip(x,k))
        X=(0.,0.,3+10*vinit)
        arrest=None
        peak=X[2]
        for j in range(round(35/h)):
            k=slope(X)
            if arrest is None and k[1]==0.:
                arrest=j*h,X[1],k[0]
            if arrest:
                assert k[1]==0.
            peak=max(peak,X[2])
            l=slope(plus(X,k,h/2))
            m=slope(plus(X,l,h/2))
            n=slope(plus(X,m,h))
            X=plus(X,[a+2*b+2*d+e for a,b,d,e in zip(k,l,m,n)],h/6)
        assert arrest and X[0]>1 and X[1]<.13
        print(h, 'arrest t, x2, v1',*(round(s,9) for s in arrest),
              'peak stress, final stress, mean rate',*(round(s,9) for s in (peak,X[2],f*slope(X)[0])))
