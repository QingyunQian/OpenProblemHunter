"""Plane-wave sheet example. Relative frequency x. Length in units 1/k0."""
import numpy as np
from scipy.signal import find_peaks
from scipy.optimize import least_squares
# Johnson & Christy, micrometres, n, k. Interpolation in wavelength.
lam,n,k=np.array([[.6168,.21,3.272],[.6595,.14,3.697],[.7045,.13,4.103],
    [.7560,.14,4.542],[.8211,.16,5.083],[.8920,.17,5.663],[.9840,.22,6.350]]).T
def mirror(x):
    u=np.interp(.756/x,lam,n)+1j*np.interp(.756/x,lam,k)
    return (1-u)/(1+u)
L=-np.angle(mirror(1))
def fields(x,frozen,profile,strength=.003,resonance=1.):
    r=mirror(1 if frozen else x)
    z=L*np.array([.08,.23,.38,.5,.62,.77,.92]) if profile==1 else L*(np.full(7,.5) if profile==0 else np.linspace(.45,.55,7))
    a=strength/(resonance**2-x*x-.024j*x)
    f=lambda d:np.exp(1j*x*d)
    t=1-r*r*f(2*L)
    src=(f(z)+r*f(2*L-z))/t
    u=np.minimum.outer(z,z)
    v=np.maximum.outer(z,z)
    G=.5j*x*f(v-u)*(1+r*f(2*u))*(1+r*f(2*L-2*v))/t
    p=a*np.linalg.solve(np.eye(len(z))-a*G,src)
    # Independent propagation. Infer unknown initial backward amplitude.
    def shoot(b):
        A=1+r*b
        last=0.
        pol=[]
        for point in z:
            A,b=A*f(point-last),b/f(point-last)
            last=point
            pol.append(a*(A+b))
            h=.5j*x*pol[-1]
            A,b=A+h,b-h
        return b/f(L-last)-r*A*f(L-last),np.array(pol)
    c,v0=shoot(0)
    d,v1=shoot(1)
    if np.max(abs(p-(v0-c*(v1-v0)/(d-c))))>1e-9:
        raise ValueError("Green vs transfer")
    return p
for g in [501,1001]:
    x=np.linspace(.85,1.15,g)
    print("grid",g)
    for spread in [0,1]:
        p,q=[np.stack([fields(y,j,spread) for y in x]) for j in (0,1)]
        avg=lambda z:z.mean(axis=1,keepdims=True)
        a=avg(p)
        ix=find_peaks(abs(a[:,0])**2,prominence=.01*np.max(abs(a)**2))[0]
        if len(ix)!=2:raise ValueError(ix)
        # exact two-peak intensity calibration for equal half-widths
        lo,hi=x[ix]
        # Least squares fit of two continuously optimized peak locations
        from scipy.optimize import minimize_scalar
        def peakloc(strength,frozen,resonance=1.):
            def cost(y):return -abs(fields(y,frozen,spread,strength,resonance).mean())**2
            return np.array([minimize_scalar(cost,bounds=(v-.009,v+.009),method="bounded",
                            options=dict(xatol=1.e-12)).x for v in [lo,hi]])
        target=peakloc(.003,False)
        coeff=least_squares(lambda s:peakloc(s[0],True)-target,[.00246],bounds=(.002,.003),
                          diff_step=1.e-4,gtol=1.e-13,ftol=1.e-13).x[0]
        print("coefficient",coeff,"continuous targets",target,"recalibrated",peakloc(coeff,True))
        q=np.stack([fields(y,1,spread,coeff) for y in x])
        print("one-parameter ratio",np.linalg.norm(p-q)/np.linalg.norm(p))
        c1,c2=least_squares(lambda s:peakloc(s[0],True,s[1])-target,[coeff,1.],
                            diff_step=1.e-6,gtol=1.e-12).x
        delta=peakloc(c1,True,c2)-target
        print("strength resonance delta",c1,c2,delta)
        assert np.max(abs(delta))<1.e-7
        q=np.stack([fields(y,1,spread,c1,c2) for y in x])
        print("frozen grid peaks",x[find_peaks(abs(avg(q)[:,0])**2,prominence=.01*np.max(abs(avg(q))**2))[0]])
        c=(lo+hi)/2
        h=(hi-lo)/2
        # pole locations c +- sqrt(h^2+w^2) - iw
        def fit(w):
            z=1/((x-c+1j*w)**2-h*h-w*w)
            return z*(np.vdot(z,a[:,0])/np.vdot(z,z))
        def loss(w):
            u=fit(w[0])-a[:,0]
            return np.r_[u.real,u.imag]
        w=least_squares(loss,[.012],bounds=(.001,.08)).x[0]
        model=fit(w)[:,None]
        norm=lambda z:np.linalg.norm(z+np.zeros_like(p))/np.linalg.norm(p)
        var=norm(p-a)
        cal=norm(model-a)
        if abs(norm(p-model)**2-var**2-cal**2)>1.e-10:raise ValueError("variance")
        print("spread",spread,"peaks",lo,hi,"width %.5f"%w)
        print("total floor fit mirror mean_mirror interaction",*(round(norm(z),5)
             for z in (p-model,p-a,a-model,p-q,a-avg(q),(p-a)-(q-avg(q)))))
        for i in ix:
            print("peak intensities / common"," ".join("%.3f"%v for v in abs(p[i]/a[i])**2))

for style,strength in [(1,1.e-7),(2,.003)]:
    p=np.stack([fields(y,0,style,strength) for y in x])
    print("extra",style,strength,"floor",norm(p-avg(p)),"peaks",x[find_peaks(abs(avg(p)[:,0])**2,prominence=.01*np.max(abs(avg(p))**2))[0]])
