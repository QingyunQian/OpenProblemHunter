"""Position-phase dipole and first-phonon derivative. Same parameters as verify.py."""
import numpy as np
a,d=.6,.4
p1=(1+d*d)**(-1.5)
p2=-3*d*(1+d*d)**(-2.5)
q=np.array([1.1,.7,1.9])
def symbols(k):
    u=4*np.sin(k/2)**2
    return u[...,2],u.sum(-1)
def f(k):
    z,l=symbols(k)
    return l/(l+a*p1*z)
z,l=symbols(q)
fp=a*p1*2*np.sin(q)*(z-l*np.array([0.,0.,1.]))/(l+a*p1*z)**2
def response(Q):
    z,l=symbols(Q)
    D=l+a*p1*z
    H=-a*p2*f(q)*(1-np.exp(-1j*Q[...,2]))/np.where(D==0,1.,D)
    total=.12+.04*np.cos(Q[...,0])+H*f(Q-q)
    dip=H*f(q)
    finite=-H*(np.sin(Q)@fp)
    return total,np.stack([dip,dip+finite])
def table(N):
    r=np.fft.fftfreq(N)*N
    Q=np.stack(np.meshgrid(r,r,r,indexing='ij'),-1)*2*np.pi/N
    full,sub=response(Q)
    return np.fft.fftn(full-sub,axes=(1,2,3))/N**3,r
def coefficients(n,h):
    # Short-circuit source from finite mixed differences of the local
    # polarization. At imposed head use the linear restoring response.
    def p(x):return x/np.sqrt(1+x*x)
    def SLF(t):
        Q=t*n
        div=1-np.exp(-1j*Q[2])
        grad=np.exp(1j*Q[2])-1
        du=1.e-3
        def mixed(dx):
            return sum(i*j*p(d+dx*(i*f(q)+j*f(Q-q))) for i in (-1,1) for j in (-1,1))/(4*dx**2)
        mix=(4*mixed(du/2)-mixed(du))/3
        S=-a*div*mix
        # E=-grad V. Charge equation l V + a div P = 0.
        head=(p(d-du*grad)-p(d+du*grad))/(2*du)
        L=symbols(Q)[1]+a*div*head
        return S,L,1.
    sp,lp,rp=SLF(h)
    sm,lm,rm=SLF(-h)
    return np.array([(sp-sm)/(2*h),(sp+sm)/(2*h*h),(rp+rm)/2,(rp-rm)/(2*h),
                     (lp+lm)/(2*h*h),(lp-lm)/(2*h**3)])
for n in np.array([[0,0,1],[1,0,1],[1,1,1],[1,0,0]]):
    B=-a*p2*f(q)
    target=np.array([1j*n[2]*B*f(q),B*(.5*n[2]**2*f(q)-1j*n[2]*fp@n),1.,0.,
                     n@n+a*p1*n[2]**2,0.])
    print("direction",n,"S1 S2 F0 F1 L2 L3",target)
    for h in [.01,.005,.0025]:
        result=coefficients(n,h)
        print("h, max error",h,np.max(abs(result-target)))
    assert np.max(abs(result-target))<1.e-5
    limit=abs(B*n[2]*(fp@n)/target[4])
    for N in (9,13):
        F,r=table(N)
        for M in (65,257,1025,4097,16385):
            Q=2*np.pi*n/M
            full,sub=response(Q)
            y=np.einsum("aijk,i,j,k->a",F,*np.exp(1j*Q[:,None]*r))
            err=abs(y+sub-full)
            print(N,M,"phase_dip full limit",*("%.8g"%v for v in (*err,limit)))
        assert abs(err[0]-limit)<1.e-4 and err[1]<1.e-4
