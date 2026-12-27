import numpy as np
from scipy.ndimage import convolve1d
def bg(R,g,L):
    # Radial finite volumes with Newton iteration.
    h=.0125
    r=h*np.arange(.5,L/h,1.)
    u=np.ones(len(r))
    from scipy.linalg import solve_banded
    a=(1-h/(2*r))**2/h**2
    b=(1+h/(2*r))**2/h**2
    for j in range(45):
        diag=a+b+g*(r<R)+6*u*u-2
        v=4*u**3
        v[-1]+=b[-1]
        u=solve_banded((1,1),np.array([np.roll(-b,1),diag,np.roll(-a,-1)]),v)
    if u.min()<=0: raise ValueError('radial background')
    return r,u
def trial(R,g,v,h,extra=0):
    H=R+13+extra
    dt=h*.35
    r=np.arange(h/2,H,h)[:,None]
    z=h*np.arange(-round(H/h),round(H/h)+1)[None,:]
    d=np.hypot(r,z)
    pot=0
    for i in (-.375,-.125,.125,.375):
        for j in (-.375,-.125,.125,.375):
            pot=pot+g/16*(np.hypot(r+i*h,z+j*h)<R)*(1+i*h/r)
    static=np.interp(d,*bg(R,g,H*2))
    damp=1.6*np.clip((np.maximum(r,abs(z))-H+5)/5,0,1)**2
    gam=1/np.sqrt(1-v*v)
    wall=lambda t:np.tanh((z-v*t)*gam)
    t=-(R+6.)/v
    l=(1-h/(2*r))/h**2
    b=(1+h/(2*r))/h**2
    # Relax the static state using precisely the finite-volume grid.
    for _ in range(round(10/h**2)):
        u=static-1
        lap=convolve1d(u,[1,-2,1],axis=1,mode='constant')/h**2
        lap+=l*(np.roll(u,1,axis=0)-u)+b*(np.roll(u,-1,axis=0)-u)
        lap[-1]-=b[-1]*u[0]
        static=static+.14*h*h*(lap+2*static*(1-static**2)-pot*static)
    u=wall(t)*(static-1.)
    prev=wall(t-dt)*(static-1.)
    sam=[(0,round(H/h)+round(s/h)) for s in (-R,0,R)]
    sam+=[(round(R/h)-1,round(H/h))]
    obs=[]
    times=[]
    # evolve the disturbance; remove numerical drift of the incident solution
    while t< (R+6.)/v+5:
        ref=wall(t)
        a=u+ref
        times.append(t)
        obs.append([a[i,j] for i,j in sam[:3]]+[(a[sam[3][0],sam[3][1]]+a[sam[3][0]+1,sam[3][1]])/2])
        lap=convolve1d(u,[1,-2,1],axis=1,mode='constant')/h**2
        lap+=l*(np.roll(u,1,axis=0)-u)+b*(np.roll(u,-1,axis=0)-u)
        lap[-1]-=b[-1]*u[0]
        acc=lap+2*u*(1-(a*a+a*ref+ref*ref))-pot*a
        nxt=(2*u-(1-damp*dt/2)*prev+dt**2*acc)/(1+damp*dt/2)
        prev,u=u,nxt
        t+=dt
    Y=np.array(obs)
    times=np.array(times)
    first=[]
    for j in range(4):
        inds=np.flatnonzero(Y[:,j]<0)
        if len(inds):
            i=inds[0]
            first.append(times[i]-dt*Y[i,j]/(Y[i,j]-Y[i-1,j]))
        else:first.append(np.nan)
    if not np.all(np.isfinite(Y)): raise ArithmeticError
    print((R,g,v,h,extra),'static',Y[0,[1,2]],'first',np.array(first),
          'end',Y[-1],'changes',np.sum(np.diff(Y<0,axis=0),axis=0),
          'far dose',dt*np.sum(Y[0,2]**2-Y[:,2]**2),flush=True)
np.set_printoptions(precision=4)
for g in [.4,4.,12.]:
    for h in [.25,.20]:
        trial(2,g,.25,h,30)
trial(2,4,.25,1/6,30)
trial(2,4,.55,.2,16)
trial(1,4,.25,.2,26)
trial(4,4,.25,.2,36)
trial(2,0,.25,.25)
