"""Directional derivative check on two pinned tissues, with Kp = k."""
from math import sqrt,hypot
from scipy.optimize import brentq
for k in (0.5,2):
    t=.25
    K=4+2*k*((2-sqrt(2))**2+2+sqrt(2)*t)
    C=4*k*t
    slope=8*k+4*k*t*(1-2*sqrt(2))
    print('k, stiffness, load derivative',k,K,slope)
    for gap in (1e-2,1e-4,1e-6,1e-8):
        # Increase the target area difference, at zero strain.
        d=k*t*(1-sqrt(2))+gap
        P=2+2*sqrt(2)-t
        def grad(x):
            l=hypot(1-x,1)
            s=2+2*l-P
            return 4*(x-d)+4*k*((s+2*x)*(1+(x-1)/l)+s*(x-1)/l)
        x=brentq(grad,0.,.1,xtol=1e-16)
        z=sqrt(2*K*x/C)
        kap=4.; tau=0.
        def jet(a,b): # distance to corner with signed y
            r=hypot(a,b)
            f=(a+z*b)/r
            g=(1+z*z-f*f)/r
            return r,f,g,-3*f*g/r
        u=jet(x-1,1);v=jet(x-1,-1);w=jet(x,0)
        for j in [u,v]:
            # left and right side lengths are both u+v. Top and bottom
            # also see 2*w. Count one of each kind per iteration.
            for h in (0,2):
                r,p,q,s=[u[i]+v[i]+h*w[i] for i in range(4)]
                kap+=k*(p*p+(2+r-P)*q)
                tau+=k*(3*p*q+(2+r-P)*s)
        B=2*kap**3/(3*tau*tau)
        print('gap %.0e xK/4gap %.8f 2B/Kx^2 %.8f'%(gap,x*K/(4*gap),2*B/K/x**2))
        if gap<1e-7: assert abs(2*B/K/x**2-1)<1e-4
