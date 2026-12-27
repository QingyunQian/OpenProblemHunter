import numpy as np
from numpy import pi, sin, cos

def run(N,M,s,A=1.,gamma=1.15,temp=.06,mix=.12,tilt=.07):
    # hbar omega = .32 eV. Real symmetric two-band Hamiltonian.
    k=2*pi*(np.arange(N)+.5)/N
    X,Y,Z=np.meshgrid(k,k,k,indexing='ij',sparse=True)
    f0=2.5-cos(Y)-cos(Z)+1j*sin(Z)
    g0=2.5-cos(Z)-cos(Y)+1j*sin(Y)
    a=b=c=d=0.
    dt=2*pi/M
    damp=np.exp(-gamma*dt)
    J=[]
    for step in range(M*4):
        t=dt*(step+.5)
        x=X+A*np.sin(t)
        f,g=f0-cos(x),g0-cos(x-s)
        u=f*g
        v=sin(x)*g+sin(x-s)*f
        r=np.abs(u)
        h=(1+.12*cos(x)+mix*cos(Y+Z))
        hp=-.12*sin(x)
        L=np.hypot(1.3,r)
        D=.72*h*r/L
        nx,nz=u.real/r,u.imag/r
        proj=v.real*nx+v.imag*nz
        tr=v.imag*nx-v.real*nz
        dp=.72*(hp*r/L+h*1.3**2*proj/L**3)
        perp=.72*h*tr/L
        o=tilt*cos(x)*cos(Y)
        op=-tilt*sin(x)*cos(Y)
        # Fermi density matrix, rho=(d 1 + a X + b Y + c Z)/2
        lo=.5-.5*np.tanh((o-D-.035)/(2*temp))
        hi=.5-.5*np.tanh((o+D-.035)/(2*temp))
        theta=(2*dt/.32)*D
        da=nx*a+nz*c
        dc=nx*c-nz*a
        m=hi-lo+(da-hi+lo)*damp
        n=(dc*cos(theta)+b*sin(theta))*damp
        b=(b*cos(theta)-dc*sin(theta))*damp
        a,c=nx*m-nz*n,nz*m+nx*n
        dn=lo+hi+(d-hi-lo)*damp
        if step>=M*2:
            J.append(-.5*np.mean(dp*(da+m)+perp*(dc+n)+op*(d+dn)))
        d=dn
    H=np.abs(np.fft.rfft(np.reshape(J,(2,M))))/M
    return H[1,[1,3,5,7,9]],np.max(abs(H[1]-H[0]))
np.set_printoptions(precision=6)
for N,M in [(24,72),(36,108),(48,144)]:
    for t in [3,5]:
        print(N,M,t,*run(N,M,t*pi/6),flush=True)
for A,gamma,mix in [(.5,1.15,.12),(1.45,1.15,.12),(1.,.85,.12),(1.,1.15,0.)]:
    for t in [3,5]:
        print('control',A,gamma,mix,t,*run(32,128,t*pi/6,A,gamma,mix=mix),flush=True)
for t in (2.,3.8,4.,4.2,6.):
    print('translation',t,*run(32,128,t*pi/6),flush=True)
