"""Polar two-level insulating crystal. Direct nonlinear solve vs interpolation."""
import numpy as np
pi=np.pi
a=.6
d=.4
p1=(1+d*d)**(-1.5)
p2=-3*d*(1+d*d)**(-2.5)
q0=np.full(3,pi)
def symbols(q):
    l=4*np.sin(q/2)**2
    return l[...,2],l.sum(-1)
def factor(q):
    z,l=symbols(q)
    return l/(l+a*p1*z)
def local(q):return .12+.04*np.cos(q[...,0])
def formula(q):
    z,l=symbols(q)
    den=np.where(l>0,l+a*p1*z,1.)
    b=-a*p2*factor(q0)*factor(q-q0)/den
    b0=-a*p2*factor(q0)**2/den
    x=1j*np.sin(q[...,2])
    return local(q)+b*(x+z/2),b0*x,b0*z/2
def table(N):
    # nine or thirteen points per direction, odd means no individual Gamma leg
    r=np.fft.fftfreq(N)*N
    Q=np.stack(np.meshgrid(r,r,r,indexing="ij"),-1)*2*pi/N
    full,dip,quad=formula(Q)
    R=np.stack([full-dip,full-dip-quad])
    return np.fft.fftn(R,axes=(1,2,3))/N**3,r
def predict(tab,Q):
    F,r=tab
    w=np.exp(1j*Q[:,None]*r)
    x=np.einsum("aijk,i,j,k->a",F,*w)
    _,p,b=formula(Q)
    return x+[p,p+b]
def direct(M,v,h):
    # Ring of cells times sublattice parity. The second momentum is (pi,pi,pi).
    Q=2*pi*np.array(v)/M
    m,j=np.indices((M,2))
    q=m[...,None]*Q+j[...,None]*pi
    z,l=symbols(q)
    l[0,0]=1.
    T=-a*z/l
    f=(-1.)**j
    g=np.exp(2j*pi*m/M)*f
    def solve(u):
        E=np.zeros_like(u)
        for _ in range(200):
            y=d+u+E
            P=y/np.sqrt(1+y*y)-d/np.sqrt(1+d*d)
            p=np.fft.fft2(P)
            y=np.fft.ifft2(T*p)
            if np.max(abs(y-E))<3e-15:break
            E=(E+y)/2
        else:raise ValueError("SCF")
        V=-a*(1-np.exp(-1j*Q[2]))*p[1,0]/l[1,0]
        u2=np.fft.fft2(u*u)[1,0]
        return (V+local(Q)*u2/2)/(2*M)
    return sum(i*j*solve(h*(i*f+j*g)) for i in (-1,1) for j in (-1,1))/(4*h*h)
for N in (9,13):
    tab=table(N)
    print("mesh",N,"M direction abs_error: dip both FD_refinement predicted_limit")
    for v in [(0,0,1),(1,0,1),(1,1,1),(1,0,0)]:
        for M in (65,257,1025):
            Q=2*pi*np.array(v)/M
            b=direct(M,v,.002)
            c=direct(M,v,.001)
            fd=(4*c-b)/3
            if abs(fd-formula(Q)[0])>3.e-6:raise ValueError("frozen solve")
            err=abs(predict(tab,Q)-fd)
            r=v[2]**2
            limit=-a*p2*factor(q0)**2*r/(2*(np.dot(v,v)+a*p1*r))
            print(M,v,*("%.5g"%x for x in (*err,abs(b-c),limit)))
            if M==1025 and (abs(err[0]-limit)>.002 or err[1]>.002):
                raise ValueError("interpolation")
