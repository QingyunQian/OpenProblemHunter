"""Spinodal paths from Kusch et al. Fig. 6, and synthetic finite-image tests."""
import numpy as np
x=np.arange(0,7.51,.5)
up=np.array([68,68,66,66,64,64,64,64,64,60,60,58,58,56,54,42.2])
down=np.array([62,62,62,62,60,60,60,60,60,60,58,58,56,54,50,39.4])
fit=(x%2==0)
# r = tilt - d, quartic = -2*b, sextic = 1
def regress(y,n):
    return np.polyfit(x[fit],y[fit],n)
a=regress(down,2)
b=regress(np.sqrt(up-down),1)
d=np.polyval(a,x)
z=np.polyval(b,x)
w=z.clip(min=0)**2
print("coefficients",a,b)
print("a_obs d,u  fit d,u coexist  width")
for row in zip(87+x,down,up,d,d+w,d+.75*w,w):
    print(" ".join("%.2f"%v for v in row))
lin=np.polyval(regress(up-down,1),x)
for test in [(~fit)&(x<7),x>=7]:
    err=np.stack([(down-d)[test],(up-d-w)[test]])
    print("rms max paired",np.round([(err**2).mean()**.5,np.max(abs(err))],3))
    print("linear paired",np.sqrt(np.mean(np.stack([(down-d)[test],(up-d-lin)[test]])**2)))
    for pred in [w,lin,np.full_like(x,(up-down)[fit].mean()),np.zeros_like(x)]:
        print("width rms",round(np.mean((pred-up+down)[test]**2)**.5,3))
for t in z:
    if t>0:
        y=1.5*t
        if abs(.75*t*t*y-t*y*y+y**3/3)>1.e-9:raise ValueError("degeneracy")
X,Y=np.mgrid[-5:5:91j,-3:3:61j].reshape(2,-1)
E=np.exp(-(X/3)**2-(Y/1.8)**2)
A=np.column_stack([Y,3**.5*X/2-Y/2,-3**.5*X/2-Y/2])*4.5
C=np.column_stack([np.ones(len(X)),X,Y,X**2,Y**2,X*Y,np.cos(A),np.sin(A)])*E[:,None]
P=np.linalg.pinv(C)
rad=3.e-3
e=rad*np.linalg.norm(P[6:],2)
print("coefficient error bound %.5f"%e)
for f in [0.,1.e-4,.02,.1]:
    for q in [0,1]:
        a0=np.array([1,0,0,.001,-.002,0,f,q*f,q*f,0,0,0])
        obs=C@a0+rad*np.cos(X+2*Y)/np.sqrt(len(X))
        v=P@obs
        u=v[6:9]-1j*v[9:]
        if np.linalg.norm(v[6:]-a0[6:])>e+1.e-12:raise ValueError("fit")
        print(f,q,"sorted contrast and closure",np.round(sorted(abs(u)),6),
              "%.5g"%(u.prod().real))
