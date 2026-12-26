# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.linalg import solve
from scipy.sparse import csr_matrix
from numpy.polynomial.legendre import leggauss
c=299792458.
eta=4.e-7*np.pi*c
def solve_masks(n,f=1.e8,Rs=.10,order=8,detail=False):
    # n panels along each millimetre.
    omega=2.*np.pi*f
    a=omega*.001/(n*c)
    length=5*n
    # Convolutions of unit-area linear and constant elements.
    p,w=leggauss(order)
    p=(1.+p)/2
    u,v=np.meshgrid(p,p)
    wu=(u*w[:,None]*w[None,:]/4).ravel()
    u=u.ravel()
    v=v.ravel()*u
    def B(x,m):
        t=np.abs(x)
        if m==1:return np.maximum(1.-t,0.)
        return np.maximum(2.-t,0.)**3/6-(2./3.)*np.maximum(1.-t,0.)**3
    def tab(m):
        i,j=np.indices((length+1,length+1))
        i=i[:,:,None];j=j[:,:,None]
        z=0.;d=0.
        for k in range(-m,m):
            for h in range(-1,1):
                # Anchor both triangles at the cell corner nearest the origin.
                l=i+k
                t=j+h
                for s,r in [(u,v),(v,u)]:
                    x=np.where(l<0,l+1-s,l+s)
                    y=np.where(t<0,t+1-r,t+r)
                    R=np.hypot(x,y)
                    values=B(x-i,m)*B(y-j,1)*np.exp(-1j*a*R)*wu
                    z=z+np.sum(values/R,axis=2)
                    d=d+np.sum(values*(-1j*a),axis=2)
        return z,d
    G,H=tab(1)
    V,W=tab(2)
    # Each directed edge runs from a pixel to its next positive neighbor.
    J=np.arange(length*length)
    e=np.arange(length*length).reshape(length,length)
    left=np.r_[e[:-1].ravel(),e[:,:-1].ravel()]
    right=np.r_[e[1:].ravel(),e[:,1:].ravel()]
    horizontal=right-left==length
    M=len(left)
    D=csr_matrix((np.r_[np.ones(M),-np.ones(M)],(np.r_[left,right],np.tile(np.arange(M),2))),shape=(length**2,M))
    x=J//length
    y=J%length
    i=np.abs(x[:,None]-x)
    j=np.abs(y[:,None]-y)
    def scalar(T):
        return D.T @ (D.T @ T[i,j]).T
    i1=np.abs(x[left,None]-x[left])
    j1=np.abs(y[left,None]-y[left])
    def vector(T):
        return np.where(horizontal[:,None]==horizontal,np.where(horizontal[:,None],T[i1,j1],T[j1,i1]),0.)
    A=eta/(4*np.pi)*1j*a*vector(V)
    C=eta/(4*np.pi)/(1j*a)*scalar(G)
    Xm=(A+.5*eta/(4*np.pi)*(1j*a*vector(W)+scalar(H)/(1j*a))).imag
    Z=A+C
    gram=np.where((horizontal[:,None]==horizontal)&
        np.where(horizontal[:,None],j1==0,i1==0),np.where((i1+j1)==0,2./3.,np.where(i1+j1==1,1./6.,0.)),0.)
    # Prescribed port current in one millimetre gap, with linear ramps on the pads.
    loc=(x[left]+1.)/n
    bridge=horizontal*(y[left]<n)*np.clip(np.minimum(loc-1.,4.-loc),0.,1.)/n
    assert abs(bridge[(loc==2)&horizontal].sum()-1.)<1.e-12
    src=Z @ bridge
    data=[]
    for mask in range(16):
        X,Y=x//n,y//n
        active=((X==0)|(X==4)|(Y==4)|((Y==0)&(X!=2)))
        for r in [1,2,3]:
            if mask&(1<<(r-1)):active|=((X==1)|(X==3))&(Y==r)
        if mask&8:active|=(X==2)&(Y==3)
        idx=np.flatnonzero(active[left]&active[right])
        sub=np.ix_(idx,idx)
        P=Z[sub]+Rs*gram[sub]
        t=solve(P,-src[idx],assume_a='sym')
        total=bridge.astype(complex);total[idx]+=t
        Zin=bridge @ (Z @ total)
        ohm=Rs*(t.conj() @ (gram[sub] @ t)).real
        rad=(total.conj() @ (Z.real @ total)).real
        magnetic=(total.conj() @ (Xm @ total)).real
        err=max(abs(Zin.real-ohm-rad),abs((total.conj() @ (Z.imag @ total)).real-Zin.imag))
        assert err<2.e-4 and magnetic>0 and Zin.imag>0
        data.append([Zin.imag/omega*1e9,magnetic/Zin.real,Zin.real,rad,1.-Zin.imag/magnetic])
    print('n f quadrature',n,f,order)
    data=np.array(data)
    for k,row in enumerate(data):
        if detail:print(k,*(f'{v:.8g}' for v in row))
    print('range R, radiation, electric fraction',*(f'{v:.5g}' for v in np.r_[np.min(data[:,2:],axis=0),np.max(data[:,2:],axis=0)]))
    best=-1
    for j in np.argsort(-data[:,0]):
        if data[j,1]>best:
            best=data[j,1]
            print('record',j,'%.7f %.7f'%tuple(data[j,:2]))
    return data
for f in [1.e7,2.5e7,5.e7,2.e8,4.e8,8.e8]:solve_masks(3,f)
a=solve_masks(3,order=8)
u=solve_masks(3,order=16)
print('quadrature test',*(f'{v:.2g}' for v in np.max(abs(u[:,:2]-a[:,:2]),axis=0)))
for n in [4,5,6,7,8]:
    Q=solve_masks(n,detail=n>=7)
    if n>4:print('max changes L and Q',*(f'{v:.6g}' for v in np.max(abs(Q[:,:2]-last[:,:2]),axis=0)))
    last=Q
