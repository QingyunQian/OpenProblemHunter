"""PC-7138. One CPU, periodic isothermal MHD, CNAB2, paired forcing."""
import numpy as np
from scipy.fft import rfftn,irfftn

def cross(a,b):
    x,y,z=a
    u,v,w=b
    return np.array([y*w-z*v,z*u-x*w,x*v-y*u])

def run(n,dt,plane,seed=7138,A=.155,B=4.,cs=10.,mu=.000004,warm=6,T=12):
    rng=np.random.default_rng(seed)
    k1=np.rint(n*np.fft.fftfreq(n)).astype(int)
    K=np.array(np.meshgrid(k1,k1,np.arange(n//2+1),indexing='ij'))
    mask=(np.sum(K*K,0)>0)&(9*np.sum(K*K,0)<n*n)
    k=K[:,mask]
    k2=(k*k).sum(0)
    wt=np.where(k[2]>0,2.,1.)
    shell=np.floor(np.sqrt(k2)+.5).astype(int)
    M=len(k2)
    def fft(a):
        return rfftn(a,axes=(1,2,3),norm='forward',workers=1)[:,mask]
    def inv(y):
        a=np.zeros((len(y),n,n,n//2+1),complex)
        a[:,mask]=y
        return irfftn(a,axes=(1,2,3),norm='forward',workers=1)
    def power(a): return (abs(a)**2).sum(0)
    def tang(a): return a-k*((k*a).sum(0)/k2)
    drive=k2<=4
    z0=(k[2]==0)
    # Build linear operator by columns ordered (u,b,cs*ln rho).
    def blocks(y):
        u,b,w=y[:3],y[3:6],y[6]
        g=1j*B*k[2]
        h=np.vstack((g*b-1j*B*k*b[2],g*u))
        h[5]-=1j*B*(k*u).sum(0)
        p=-1j*cs*k*w
        return h,p
    diss=mu*k2**3
    def lin(y):
        h,p=blocks(y)
        h[:3]+=p
        return np.vstack((h-diss*y[:6],-1j*cs*(k*y[:3]).sum(0)))
    L=np.array([lin(col[:,None]*np.ones((7,M))) for col in np.eye(7)]).transpose(2,1,0)
    I=np.eye(7)
    G=np.linalg.inv(I-.5*dt*L)
    F=2*G-I
    def matmul(m,y):return np.einsum('kij,jk->ik',m,y)
    def nonlin(y):
        u,b,w=y[:3],y[3:6],y[6]
        rows=inv(np.vstack([y,1j*cross(k,u),1j*cross(k,b),1j*k*w]))
        U,H,W,om,J,grad=rows[:3],rows[3:6],rows[6],rows[7:10],rows[10:13],rows[13:]
        field=H.copy()
        field[2]+=B
        a=fft(np.concatenate((cross(U,om),cross(J,H),cross(U,H),
                  np.expm1(-W/cs)*cross(J,field),
                  (.5*(U*U).sum(0))[None],-(U*grad).sum(0)[None])))
        return np.vstack([a[:3]-1j*k*a[12],a[3:6],1j*cross(k,a[6:9]),a[9:12],a[13]])
    def force():
        # Fixed 8^3 grid used only to generate identical real band-limited noise.
        a=rfftn(rng.normal(size=(3,8,8,8)),axes=(1,2,3),norm='forward',workers=1)
        f=np.zeros((3,M),complex)
        f[:,drive]=a[:,*k[:,drive]]
        f=tang(f)
        if not plane:f[:,z0]=0
        return f*np.sqrt(2*A/(.04*np.sum(wt*power(f))))
    y=np.zeros((7,M),complex)
    pieces=np.zeros((4,15,M))
    peak=0.
    for it in range(round((warm+T)/dt)):
        if it%round(.04/dt)==0: f=force()
        N=nonlin(y)
        if it==0:Nold=N
        inc=1.5*N-.5*Nold
        Nold=N
        adv=inc[:3]
        mag=inc[3:9]
        rho=inc[9:12]
        rhs=np.vstack([adv+mag[:3]+rho+f,mag[3:],inc[12]])
        nxt=matmul(F,y)+dt*matmul(G,rhs)
        if it>=round(warm/dt):
            m=.5*(nxt+y)
            u,b=m[:3],m[3:6]
            h,p=blocks(m)
            E=power(u)+power(b)
            R=power(u)-power(b)
            def ip(a,v):return np.real((a.conj()*v).sum(0))
            # Columns of the two exact discrete quadratic budgets.
            common=np.array([ip(u,f),ip(u,adv),ip(u,rho),ip(u,p)])
            a=ip(u,mag[:3])
            c=ip(b,mag[3:])
            g=ip(u,h[:3])
            assert np.max(abs(g+ip(b,h[3:])))<1.e-11
            weak=z0&(power(b)<.1*power(u))&(power(np.vstack([adv+mag[:3]+rho,mag[3:]]))<.09*B**2*k2*E)
            i=it-round(warm/dt)
            pieces[4*i//round(T/dt)]+=np.vstack([E,R,common,a+c,a-c,2*g,
                     (power(nxt[:3])-power(y[:3]))/(2*dt),
                     (power(nxt[3:6])-power(y[3:6]))/(2*dt),
                     E*weak,R*weak,power(m[6:7])/cs**2,power(u)])
            peak=max(peak,np.max(np.abs((k*b).sum(0))))
        y=nxt
        if it%200==0:
            assert np.isfinite(y).all() and np.sum(wt*power(y))<50
    pieces*=wt*4/round(T/dt)
    a=pieces.mean(0)
    print('N dt force_plane',n,dt,int(plane),'Ms MA sigma_ln_density divergence',
          *np.round([np.sqrt(a[14].sum())/cs,np.sqrt(a[14].sum())/B,np.sqrt(a[13].sum()),peak],7))
    def budgets(a):
        C=a[2:6]
        e=np.vstack((C,a[6],0*a[8],-a[9]-a[10]))/diss
        r=np.vstack((C,a[7],a[8],-a[9]+a[10]))/diss
        assert np.max(abs(e.sum(0)-a[0]))<1.e-8
        assert np.max(abs(r.sum(0)-a[1]))<1.e-8
        return e,r
    e,r=budgets(a)
    print('k E R R/E E0/E R0/E Ew/E Rw/E | R sources/E: drive adv dens press mag guide -storage | E sources/E')
    for j in range(1,n//3+1):
        q=shell==j
        E,R=a[:2,q].sum(1)
        if E==0:continue
        print(j,*np.round(np.r_[E,R,R/E,a[:2,q&z0].sum(1)/E,a[11:13,q].sum(1)/E,
                    r[:,q].sum(1)/E,e[:,q].sum(1)/E],6))
    print('block E R/E R0/E Rw/E | band E3 E4 E5')
    for z in pieces:
        energy=z[0].sum()
        print(*np.round(np.r_[energy,z[1].sum()/energy,z[1,z0].sum()/energy,z[12].sum()/energy,
                               [z[0,shell==j].sum() for j in (3,4,5)]],6))
    print('Global E R/E R0/E Rw/E')
    print(*np.round(np.r_[a[0].sum(),a[1].sum()/a[0].sum(),a[1,z0].sum()/a[0].sum(),a[12].sum()/a[0].sum()],6))

if __name__=='__main__':
    run(30,.008,True)
    run(30,.008,False)
