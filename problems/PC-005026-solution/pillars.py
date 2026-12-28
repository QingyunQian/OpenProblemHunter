# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import solve
kB,T,h,c=1.381e-23,5770.2,6.626e-34,299792458.
period=1.5
depth=.62
base=.11
width=(.16,.24)
left=(.38-.16/2,.1-.24/2)
sigma=3100.e-6*(base+sum(width)*depth/period)
films=np.array([0,40,80,120,160])
dt=films*.001
mass=sigma+2.203e-6*films
def integrate(n,b,mirror=False,detail=False):
    I=np.eye(2*b+1,dtype=complex)
    m=np.arange(-b,b+1)
    q=m[:,None]-m[None,:]
    profile=sum((w/period)*np.sinc(q*w/period)*np.exp(-2j*np.pi*q*(x+w/2)/period) for w,x in zip(width,left))
    if mirror:profile=profile.conj()
    power=np.zeros((2,len(dt),4))
    errors=[]
    flux=0.
    for frequency in (np.arange(n)+.5)*700/n+200:
        nu=frequency*1e12
        wl=c/nu*1e6
        w=wl*wl
        k=2*np.pi/wl
        substrate=1.+3.0249*w/(w-.1353406**2)+40314*w/(w-1239.842**2)
        coat=1.+sum(a*w/(w-l*l) for a,l in [(.6961663,.0684043),(.4079426,.1162414),(.8974794,9.896161)])
        energy=(6.957e8/149597870700.)**2*(2*np.pi*h/c**2)*nu**3/np.expm1(h*nu/(kB*T))*700e12/n
        flux+=energy
        E=I+(substrate-1)*profile
        B=I+(1./substrate-1)*profile
        x=m*wl/period
        q0=np.sqrt(1.-x*x+0j)
        qs=np.sqrt(substrate-x*x+0j)
        qc=np.sqrt(coat-x*x+0j)
        A=np.exp(1j*base*k*qs)
        D=np.exp(1j*dt[:,None]*k*qc)
        for tm in (0,1):
            y0=q0
            ys=qs/(substrate if tm else 1.)
            yc=qc/(coat if tm else 1.)
            if tm:
                lam,W=eigh(I-x[:,None]*solve(E,I)*x,B)
            else:
                lam,W=eigh(E-np.diag(x*x))
            l=np.sqrt(lam+0j)
            V=(B @ W if tm else W)*l
            C=np.exp(1j*depth*k*l)
            # Pillar illumination. Load the lower face with the sheet
            # terminated by the coating and vacuum. Keep both wave senses.
            r=(y0-yc)/(y0+yc)
            s=(yc-ys)/(yc+ys)
            d=1.+r*s*D**2
            rd=-(s+r*D**2)/d
            td=(1-r)*(1-s)*D/d
            rho=rd*A*A
            Y=ys*(1-rho)/(1+rho)
            G=solve(Y[:,:,None]*W+V,(V-Y[:,:,None]*W)*C)
            U=W+(W*C)@G
            P=V-(V*C)@G
            a=solve(y0[:,None]*U+P,np.broadcast_to(2*I[b],(len(dt),len(m)))[:,:,None])
            r=(U@a)[:,:,0]-I[b]
            t=td*A/(1+rho)*(W@((np.diag(C)+G)@a))[:,:,0]
            Rn=abs(r)**2*q0.real
            Tn=abs(t)**2*q0.real
            errors.append(max(abs((Rn+Tn).sum(axis=1)-1.)))
            power[tm]+=energy*np.array([Rn.sum(axis=1),Tn.sum(axis=1),Rn @ x,Tn @ x]).T
    F=-power.mean(axis=0)[:,2:].sum(axis=1)*1.e9/c
    print('samples, angular cutoff',n,b,'flux %.7f'%flux,'flux-conserving',max(errors)<1.e-9)
    assert max(errors)<5.e-8
    print('force',*(f'{a:.6f}' for a in F))
    print('acceleration',*(f'{a:.5f}' for a in .001*F/mass))
    if detail:
        for i in range(len(dt)):
            d=power.mean(axis=0)[i]
            print(films[i],*(f'{v:.6f}' for v in [mass[i]*1e3,d[0]/flux,*list(-d[2:]*1.e9/c),*(-power[:,i,2:].sum(axis=1)*1e9/c),.001*F[i]/(mass[i]+.005)]))
    return F

g=integrate(173,11)
v=integrate(173,11,mirror=True)
assert max(abs(g+v))<1.e-7
for n,b in [(1400,12),(1400,20),(2800,24),(2800,32),(5600,32)]:
    force=integrate(n,b,detail=n==5600)
    print('crossings in g/m2')
    for i,j in [(0,1),(0,2),(1,2),(0,3),(0,4),(2,3),(3,4)]:
        x=(force[i]*mass[j]-force[j]*mass[i])/(force[j]-force[i])
        print(i,j,'%.6f'%(1000*x))
