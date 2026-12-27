# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.fft import fft2,ifft2,fftfreq

def hall(rho,N=192,B=8,n=192,s=1,Dp=4.,M=3.,Q=20.,w=.4,H=1.6):
    x=np.arange(-N//2,N//2)*(B/N)
    y=x[:,None]
    R=np.hypot(x,y)
    active=R<1
    r=R[active]
    beta=np.pi*(1-r)**2*(1+2*r)
    a=M*np.sin(beta)*np.exp(1j*s*np.arctan2(y,x)[active])
    h=M*np.cos(beta)
    D=np.array([1.,.8,Dp])[:,None,None]/(2*Q)
    k=fftfreq(N,B/(2*np.pi*N))
    dt=2*H/n
    T=np.exp(-.5j*dt*D*(k**2+k[:,None]**2))
    U=np.zeros_like(T)
    U[0]=np.exp(-((x+H)**2+y**2)/w**2/2+1j*Q*x)
    U[2]=1
    F=(abs(U[0])**2).sum()
    V=ifft2(T*fft2(U))
    T2=T*T
    def rhs(W,g):
        I,S,P=W
        return 1j*np.array([np.conj(g*P)*S,g*P*I,rho*np.conj(g*I)*S])
    dep=dev=phase=Smax=0.
    phi=np.arange(256)*np.pi/128
    circle=(1+np.array([np.sin(phi),np.cos(phi)])/B)*(N/2)
    track=[]
    gap=1.
    for i in range(n):
        z=-H+i*dt
        u=V[:,active]
        g=a*np.exp(2j*z*h)
        e=np.exp(1j*dt*h)
        u1=dt*rhs(u,g)
        u2=dt*rhs(u+u1/2,g*e)
        u3=dt*rhs(u+u2/2,g*e)
        u4=dt*rhs(u+u3,g*e*e)
        u+=(u1+2*u2+2*u3+u4)/6
        P=u[2]
        dep=max(dep,1-(abs(P)**2).min())
        dev=max(dev,np.linalg.norm(a*(P-1))/np.linalg.norm(a))
        phase=max(phase,np.linalg.norm(a*P.imag)/np.linalg.norm(a))
        gap=min(gap,np.hypot(abs(a*P),h).min()/M)
        V[:,active]=u
        if (i+1)%(n//8)==0:
            Pc=map_coordinates(V[2],circle,order=3)
            wind=np.angle(np.roll(Pc,-1)*Pc.conj()).sum()/(2*np.pi)
            track.append((int(round(wind)),abs(Pc).min()))
        Smax=max(Smax,(abs(V[1])**2).sum()/F)
        V=ifft2((T2 if i<n-1 else T)*fft2(V))
    J=abs(V)**2
    S=J[1].sum()/F
    bal=max(abs(S+J[0].sum()/F-1),abs((J[2]-1).sum()/F+rho*S))
    p=abs(fft2(V))**2/F/N**2
    vy,vx=[(p[:2]*2*D[:2]*k1).sum() for k1 in (k[:,None],k)]
    X,Y=[(J[:2]*a1).sum()/F for a1 in (x,y)]
    tail=p[:,np.maximum(abs(k),abs(k[:,None]))>.75*np.pi*N/B].sum()
    edge=(J[:2,R>.45*B]).sum()/F
    print(s,rho,N,B,n,Dp,'%.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.2e %.2e %.2e'%
          (vy,vx,Y,X,S,Smax,dep,dev,phase,gap,bal,tail,edge))
    print('pump winding',' '.join(str(q) for q,u in track),'minmod %.4g'%min(u for q,u in track),'idler vy %.6g'%((p[0]*2*D[0]*k[:,None]).sum()))
    assert bal<1e-5 and tail<1e-5 and edge<1e-4
    return np.array([vy,Y,S])
print('s rho N B n Dp vy vx Y X S Smax dep dev imag gap balance tail edge')
if __name__=='__main__':
    base={i:hall(i) for i in [0,.5,2,3,4,5,7,9]}
    flipped=hall(5,s=-1)
    assert abs(flipped-base[5]*[-1,-1,1]).max()<1e-5
    for i in [0,5,9]:
        fine=hall(i,256,8,384)
        assert abs(fine-base[i]).max()<3e-4
    for q in [hall(5,192,8,384),hall(5,288,12,192)]:
        assert abs(q-base[5]).max()<3e-4
    assert base[0][0]<-.025 and base[5][0]>.005 and base[9][0]<-.001
    print('PASS')

    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from scan import families,cases,ratios,calc
    rows=np.loadtxt('scan.txt')
    assert len(rows)==len(list(cases())) and np.isfinite(rows).all()
    d={}
    for x,tag in zip(rows,cases()):
        k,r,l=tag
        np.testing.assert_allclose(x[:7],[k,r,l,*families[k]])
        assert abs(x[7]-x[18]-x[19])<1.e-10
        assert abs(x[20:23].sum()-x[10]-x[23])<1.e-10
        d[tag]=x
    print('family, setting, Vy at standard powers',ratios)
    for i,p in enumerate(families):
        y=np.array([d[i,r,0][7] for r in ratios])
        print(i,p,' '.join('%+.6f'%v for v in y))
        fine=np.array([d[i,r,1][7] for r in (0,4,5,9,12)])
        print('fine',i,' '.join('%+.6f'%v for v in fine))
    for level in (0,1,2):
        z=rows[rows[:,2]==level]
        print('mesh',level,len(z),'max balance, tail, outer probe, angular defect',*(f'{t:.4g}' for t in np.max(abs(z[:,[15,16,17,23]]),axis=0)))
        if level:
            diff=np.array([x-d[int(x[0]),x[1],0] for x in z])
            print('max differences vy, Y, S',*(f'{t:.4g}' for t in np.max(abs(diff[:,[7,9,10]]),axis=0)))
            print('sign disagreements',[(int(x[0]),x[1]) for x in z if x[7]*d[int(x[0]),x[1],0][7]<=0])
    for r in (3.1,3.2,3.3,7.6,7.7,7.8,7.9):
        print('bracket',r,'%.9f %.9f'%(d[0,r,0][7],d[0,r,1][7]))
    for k in [(0,5,1),(0,5,2),(2,5,0),(6,5,0),(9,5,0),(10,5,0)]:
        x=d[k]
        print(k,'Li Ls Lp Cs and vy',*(f'{v:.6f}' for v in x[[20,21,22,10,7]]))
        if k[2]==0:np.testing.assert_allclose(x,calc(*k),atol=2.e-8,rtol=1.e-5)
    print('scan replay passed')

    from wide import targets
    a=np.loadtxt('wide.txt')
    np.testing.assert_allclose(a[:,:2],targets)
    assert np.isfinite(a).all()
    mv=np.zeros(3)
    for v,(k,r) in zip(a,targets):
        ref=d[k,r,0]
        assert v[2]*ref[7]>0
        assert abs(v[2]-v[13]-v[14])<1e-10
        assert abs(v[15:18].sum()-v[5]-v[18])<1e-10
        mv=np.maximum(mv,abs(v[[2,4,5]]-ref[[7,9,10]]))
        print('wide',k,r,'%+.9f %+.9f'%(v[2],v[-1]))
    assert np.max(mv)<.0003
    for k in range(16):
        changes=np.count_nonzero(np.diff([np.sign(d[k,r,0][7]) for r in ratios]))
        assert changes==(2 if k in (0,1,5,7,8,11,14) else 0)
    print('wide max differences',*(f'{z:.4g}' for z in mv))
    print('wide balance, tail, edge, angular residual',*('%.4g'%z for z in abs(a[:,[10,11,12,18]]).max(0)))
    print('wide sweep passed')
