def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,pi
from cmath import exp
def run(d,J,D,g,T,n,share=True,s=.30,H=.001):
    # detuning D relative to continuum threshold at zero height
    h=T/n
    x=(-d/2,d/2)
    a=[(1/sqrt(2),1/sqrt(2),0j,0j)]
    B=[-1j*g*y for y in x]
    dB=[-1j*y for y in x]
    K=[]
    for k in range(n+1):
        t=h*k
        u=2*s*s+.5j*t
        base=-J**2*(2*s*s/u)**.5*exp(1j*D*t-s*s*g*g*t*t/2-1j*g*g*t**3/24)
        v=[];w=[]
        for i in x:
            for j in x:
                c=base*exp(-(i-j)**2/(4*u)-1j*g*(i+j)*t/2) if share or i==j else 0j
                v.append(c)
                w.append(c*(-s*s*g*t*t-1j*g*t**3/12-1j*(i+j)*t/2))
        K.append(tuple(v+w))
    def solve(r0,r1):
        A=1-h*B[0]/2-h*h*K[0][0]/4
        F=1-h*B[1]/2-h*h*K[0][3]/4
        b=-h*h*K[0][1]/4-1j*H*h/2
        return ((F*r0-b*r1)/(A*F-b*b),(A*r1-b*r0)/(A*F-b*b))
    p,q,u,v=a[0]
    prev=B[0]*p+1j*H*q,B[1]*q+1j*H*p,dB[0]*p,dB[1]*q
    for k in range(1,n+1):
        f0=f1=r0=r1=0j
        for j,(l,m,w,z,dl,dm,dw,dz) in enumerate(K[k:0:-1]):
            x0,x1,y0,y1=a[j]
            f0+=l*x0+m*x1; f1+=w*x0+z*x1
            r0+=l*y0+m*y1+dl*x0+dm*x1; r1+=w*y0+z*y1+dw*x0+dz*x1
            if j==0:f0*=.5;f1*=.5;r0*=.5;r1*=.5
        P,Q=solve(p+h/2*(prev[0]+h*f0),q+h/2*(prev[1]+h*f1))
        U,V=solve(u+h/2*(prev[2]+h*r0+dB[0]*P),v+h/2*(prev[3]+h*r1+dB[1]*Q))
        new=P,Q,U,V
        prev=tuple(2*(b-c)/h-f for b,c,f in zip(new,a[-1],prev))
        a.append(new)
        p,q,u,v=new
    S=abs(p)**2+abs(q)**2
    b=p.conjugate()*u+q.conjugate()*v
    check(0<S<1)
    pops=4*b.real**2/(S*(1-S))
    coh=4*abs(p*v-q*u)**2/S
    return S,pops,coh,pops+coh
for d,J,D in [(7,.36,1),(7,.5,1),(10,.5,1),(10,.5,2),(4,.5,1),(7,.36,.5)]:
    def ratio(n,H=.001):
        args=d,J,D,.025,20,n
        A=run(*args,H=H)
        B=run(*args,False,H=H)
        return A[3]/B[3],A[3],B[3],A[0],A[1],A[2]
    lo,med,hi=map(ratio,[200,400,800])
    flat=ratio(400,0)
    print((d,J,D),'ratios',*(round(t[0],5) for t in (lo,med,hi,flat)),'QFI pair, S, Fpop, Fcoh',*(round(x,5) for x in hi[1:]))
    check(abs(hi[0]-med[0])<.01 and (hi[0]-1)*(flat[0]-1)>0)
    S,_,coh,_=run(d,J,D,.025,20,400,False,H=0)
    check(abs(coh/(S*(d*20)**2)-1)<.003)
    print('control survival at transit %.5f'%run(d,J,D,.025,d/sqrt(2*D),200,False,H=0)[0])
