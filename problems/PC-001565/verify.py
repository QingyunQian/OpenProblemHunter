"""Honeycomb pulse experiment. Units of hopping and bond length."""
import numpy as np
pi=np.pi
d=np.array([[1.,0],[-.5,3**.5/2],[-.5,-3**.5/2]])
def dot(a,b):return np.sum(a*b,axis=-1)
def run(m,circ,g,L):
    k=np.stack(np.meshgrid(np.arange(g)/g,np.arange(g)/g),-1).reshape(-1,2)
    e=np.exp(2j*pi*k@np.linalg.inv((d[1:]-d[0]).T)@d.T)
    om=1.15
    end=6*pi/om
    dt=end/L
    def data(t):
        a=om*t
        w=np.sin(a/6)**2
        wp=om*np.sin(a/3)/6
        p=np.array([np.sin(a),-circ*np.cos(a)])
        F=-.45*(wp*p+w*om*np.array([np.cos(a),circ*np.sin(a)]))
        u=e@np.exp(.45j*w*d@p)
        return np.stack((u.real,u.imag,np.full_like(u.real,m)),1),F,w,wp,p
    def grad(p,factor):
        u=e@(np.exp(.45j*np.sin(t*om/6)**2*d@p)[:,None]*factor)
        return np.stack((u.real,u.imag,np.zeros_like(u.real)),2)
    b=data(0)[0]
    r=-b/np.linalg.norm(b,axis=1)[:,None]
    def flow(b,r):return 2*np.cross(b,r)
    rows=[]
    for i in range(L):
        t=i*dt
        b,F,w,wp,p=data(t)
        E=np.linalg.norm(b,axis=1)
        n=b/E[:,None]
        v=grad(p,1j*d)
        vn=dot(v,n[:,None,:])
        dn=(v-vn[:,:,None]*n[:,None,:])/E[:,None,None]
        rN=dot(r,n)
        J=-dot(r[:,None,:],v).mean(0)
        tr=-(rN[:,None]*vn).mean(0)
        an=.5*np.mean(rN*dot(n,np.cross(dn[:,0],dn[:,1])))*np.array([F[1],-F[0]])
        D=np.cross(n[:,None,:],dn)/2
        pol=-dot(r[:,None,:],D).mean(0)
        V=grad(p,-d*(d@F)[:,None])
        mixed=(V-(vn@F)[:,None,None]*dn-vn[:,:,None]*(F@dn)[:,None,:])/E[:,None,None]
        mix=-dot(r[:,None,:],np.cross(n[:,None,:],mixed)).mean(0)/2
        rows.append([J*w,tr*w,an*w,mix*w,-pol*wp,-pol*w])
        mid=data(t+dt/2)[0]
        k1=flow(b,r)
        k2=flow(mid,r+k1*dt/2)
        k3=flow(mid,r+k2*dt/2)
        k4=flow(data(t+dt)[0],r+k3*dt)
        r+=dt/6*(k1+2*k2+2*k3+k4)
    A=np.array(rows)
    h=np.arange(1,8)
    X=np.einsum('ht,tci->chi',np.exp(6j*pi*h[:,None]*np.arange(L)/L)/L,A)
    J,tr,an,mix,P,Q=X
    inter=P+1j*h[:,None]*om*Q
    Y=np.array([J,tr,inter,an,mix])
    return Y,np.max(abs(J-tr-an-mix-inter)),np.max(abs(dot(r,r)-1))
for m in [.35,1.15]:
    for c in [0,1]:
        print("mass circular",m,c)
        prev=None
        for g,l in [(42,384),(60,576),(78,768)]:
            y,f,n=run(m,c,g,l)
            print(g,l,"sum norm shift","%.2g %.2g"%(f,n),
                  "-" if prev is None else "%.3g"%np.max(abs(y-prev)))
            prev=y
        if f>2e-6 or n>4e-5:raise ValueError("convergence")
        print("h |J|^2 tra/J ter/J ano/J mix/J cross/J removal/J S3mix S3tot")
        for h,Y in enumerate(y.transpose(1,0,2),1):
            J=Y[0]
            M=Y[-1]
            t=np.vdot(J,J).real
            cross=2*np.vdot(J-M,M).real
            def s(z):return 2*(z[0].conjugate()*z[1]).imag/np.vdot(z,z).real
            print(h,"%.5g"%t,*("%.5g"%z for z in [*(np.sum(abs(Y[1:])**2,1)/t),
                 cross/t,1-np.vdot(J-M,J-M).real/t,s(M),s(J)]))
