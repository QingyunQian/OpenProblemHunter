# SPDX-License-Identifier: Apache-2.0
"""Read the reduced statistics, reanalyse snapshots or regenerate the full experiment."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.optimize import brentq

n=48
nu=.0105
K=np.array(np.meshgrid(np.fft.fftfreq(n)*n,np.fft.fftfreq(n)*n,np.fft.rfftfreq(n)*n,indexing='ij'))
k2=np.sum(K**2,0)
w=np.where(K[2]!=0,2,1)
axes=(1,2,3)
def ft(v):return rfftn(v,axes=axes)
def phys(v):return irfftn(v,axes=axes,s=(n,n,n))
def resh(v):return np.moveaxis(v,0,-1).reshape(-1,3)
def strain(u):
    m=ft(u)
    D=np.stack([resh(phys(1j*k*m)) for k in K],axis=2)
    assert np.mean(np.trace(D,axis1=1,axis2=2)**2)<1.e-10
    return .5*(D+D.transpose(0,2,1))
def spectrum(uh):return np.sum(abs(uh)**2,0)*w/n**6
def flux(u):
    h=ft(u)
    om=phys(1j*np.cross(K,h,axis=0))
    g=ft(np.cross(u,om,axis=0))
    T=(h.conj()*g).sum(0).real*w/n**6
    # Remove roundoff-scale velocity outside the retained ball.
    T[k2>225.01]=0
    assert abs(T.sum())<5e-7
    return [-T[k2<=q*q+.001].sum() for q in range(2,11)]
def eig(A):
    val,v=np.linalg.eigh(A)
    return val[:,::-1],v[:,:,::-1]
def direction_ratio(v,E):
    x=np.einsum('pji,pj->pi',E,v)**2
    return x.sum(0)/x.sum()
def pair(ref,member,ell):
    g=member-ref
    E=eig(strain(ref))[1]
    one=direction_ratio(resh(g),E)
    # Xi eigenvectors proportional to normalized delta-u +/- e_r.
    # Use orthogonal lines separated by the nearest grid lag to the filter width.
    lag=max(1,int(np.floor(ell*n/(2*np.pi)+.5)))
    two=np.zeros(3)
    hs=np.zeros(3)
    for j in range(3):
        h=resh(np.roll(ref,-lag,axis=j+1)-ref)
        h=h/np.linalg.norm(h,axis=1)[:,None]
        a=h+np.eye(3)[j]
        a/=np.linalg.norm(a,axis=1)[:,None]
        b=h-np.eye(3)[j]
        b/=np.linalg.norm(b,axis=1)[:,None]
        E=np.stack([a,np.cross(a,b),b],axis=2)
        two+=direction_ratio(resh(np.roll(g,-lag,axis=j+1)-g),E)/3
        hs+=direction_ratio(resh((np.roll(g,-lag,axis=j+1)+g)*.5),E)/3
    assert np.isclose(hs.sum(),1.)
    return dict(local=one,relative=two,half_sum=hs,lag=lag)
def geometry(U,C,P,skip=1):
    D=strain(U)[::skip]
    C=C[::skip]
    l,E=eig(D)
    mu,A=eig(C)
    assert mu.min()>-1e-10
    ang=np.abs(A.transpose(0,2,1)@E)
    B=ang**2
    c=np.einsum('pi,pij->pj',mu,B)
    diag=-l*c
    T=diag.sum(1)
    direct=-np.sum(C*D,axis=(1,2))
    assert np.max(abs(direct-T))<1e-9
    tr=mu.sum(1)
    dev=C-tr[:,None,None]/3*np.eye(3)
    dn=np.linalg.norm(dev,axis=(1,2))*np.linalg.norm(D,axis=(1,2))
    z=T/dn
    assert np.isfinite(z).all() and max(abs(z))<=1.00001
    R=spectrum(ft(U))
    omega=(k2*R).sum()
    f=lambda x:np.sum(P*k2*np.exp(-k2*x*x/np.pi**2))-omega
    ell=brentq(f,0,10) if f(0)>0 else 0.
    keep=(mu[:,0]-mu[:,1]>.10*tr)&((l[:,1]-l[:,2])>.1*np.linalg.norm(l,axis=1))
    return dict(ell=ell,cutoff=np.pi/ell if ell else None,omega=omega,
            c=c.mean(0),frac=c.mean(0)/tr.mean(),q=c.var(0),T=diag.mean(0),
            local_frac=(c/tr[:,None]).mean(0),mu=mu.mean(0),ET=.5*tr.mean(),
            align=B.mean(0),degrees=np.degrees(np.arccos(np.minimum(1.,ang))).mean(0),
            tail=(ang>.9).mean(0),tight=(B[keep,0,2]).mean(),tight_count=keep.mean(),
            cosine=z.mean(),cos_q=np.quantile(z,[.1,.5,.9]),positive=(T>0).mean(),
            cos_weighted=T.mean()/dn.mean(),parallel=(z>.9).mean(),
            net=T.mean(),natural_cancel=-diag[:,:2].mean(0).sum()/diag[:,2].mean(),
            frobenius_error=np.sqrt(1.-np.mean(z**2)),
            residual=max(abs(T-direct)))
def cross_fit(U,Q,P,L):
    # Independent groups give products of first moments at fixed reference.
    import itertools
    C=[]
    D=[]
    for m,q in zip(U,Q):
        D.append(strain(m))
        x=resh(m)
        cov=(q-x[:,:,None]*x[:,None,:])*(L//4)/(L//4-1)
        C.append(cov-np.trace(cov,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3)
    def dot(a,b):
        return np.einsum('pij,pij->p',a,b)
    CD=[[dot(c,d) for d in D] for c in C]
    prod=[]
    for a,b in itertools.combinations(range(4),2):
        c,d=sorted(set(range(4))-{a,b})
        den=np.mean(dot(C[a],C[b])*dot(D[c],D[d]))
        num=.5*np.mean(CD[a][c]*CD[b][d]+CD[a][d]*CD[b][c])
        prod.append([den,num])
    den,num=np.mean(prod,axis=0)
    om=2*np.mean([np.mean(dot(D[a],D[b])) for a,b in itertools.combinations(range(4),2)])
    f=lambda x:np.sum(P*k2*np.exp(-k2*x*x/np.pi**2))-om
    ell=brentq(f,0,10) if f(0)>0 and f(10)<0 else 0.
    return dict(net=-np.mean([np.mean(CD[a][b]) for a in range(4) for b in range(4) if a!=b]),
                products=prod,angular_deficit=1-num/den,cutoff=np.pi/ell if ell else None)
def analyse(folder,L,indices):
    out=[]
    for i in indices:
        digest={}
        def read(j):
            p=folder/('snap_%d_%d.bin'%(i,j))
            raw=p.read_bytes()
            digest[p.name]=hashlib.sha256(raw).hexdigest()
            return np.frombuffer(raw,np.float32).reshape(3,n,n,n).astype(float)
        ref=read(0)
        P=spectrum(ft(ref))
        U=np.zeros((4,3,n,n,n))
        Q=np.zeros((4,n**3,3,3))
        for j in range(1,L+1):
            u=read(j)
            x=resh(u)
            U[j%4]+=u
            Q[j%4]+=x[:,:,None]*x[:,None,:]
            if j==1:pair_member=u
        U/=L//4
        Q/=L//4
        cross=cross_fit(U,Q,P,L)
        U=.5*(U[:2]+U[2:])
        Q=.5*(Q[:2]+Q[2:])
        def calc(U,Q,skip):
            m=resh(U)
            return geometry(U,Q-m[:,:,None]*m[:,None,:],P,skip)
        a=calc(U.mean(0),Q.mean(0),1)
        a.update(cross=cross,step=i,Eref=.5*P.sum(),epsref=nu*(P*k2).sum(),flux=flux(ref),
                 pair=pair(ref,pair_member,a['ell']),half=[calc(U[t],Q[t],7) for t in range(2)],sha256=digest)
        out.append(a)
        print('analysed',i,a['cutoff'],a['frac'],a['T'],a['cosine'],flush=True)
    return dict(L=L,rows=out)
def display(data):
    np.set_printoptions(precision=4,suppress=True)
    rows=data['rows']
    E=np.mean([r['Eref'] for r in rows])
    eps=np.mean([r['epsref'] for r in rows])
    print('members, Eref, epsref, Re_lambda, Kmax eta:',data['L'],*[round(x,5) for x in [E,eps, (2*E/3)*np.sqrt(15/(nu*eps)),15*(nu**3/eps)**.25]])
    print('mean forward flux at k=2 to 10',np.mean([r['flux'] for r in rows],axis=0))
    for r in rows:
        c=np.array(r['c'])
        a=np.array(r['align'])
        T=np.array(r['T'])
        assert np.max(abs(a.sum(1)-1))<1.e-7 and np.max(abs(a.sum(0)-1))<1.e-7
        assert np.all(c>=0) and np.isclose(r['ET']*2,c.sum())
        assert T[0]<=0<=T[-1] and np.isclose(T.sum(),r['net']) and r['residual']<1e-8
        assert np.isclose(T[-1]*(1-r['natural_cancel']),r['net'])
        print('\nstep',r['step'],'ell %.4f k* %.4f half trace %.6f'%(r['ell'],r['cutoff'] or 0,r['ET']))
        print('c, shares',c,np.array(r['frac']))
        print('T, sum, cancellation',T,round(r['net'],6),round(r['natural_cancel'],4))
        print('mean cos^2\n',a)
        print('mean degrees\n',np.array(r['degrees']))
        print('leading/compressive |cos|>.9 %.4f, separated mean cos^2 %.4f'%(r['tail'][0][2],r['tight']))
        print('stress cosine mean %.4f weighted %.4f quantiles'%(r['cosine'],r['cos_weighted']),np.array(r['cos_q']))
        print('transfer positive %.4f near parallel %.4f deviator residual %.4f'%(r['positive'],r['parallel'],r['frobenius_error']))
        print('pair local and relative shares, lag',np.array(r['pair']['local']),np.array(r['pair']['relative']),r['pair']['lag'])
        print('pair half sum',np.array(r['pair']['half_sum']))
        cross=r['cross']
        den,num=np.mean(cross['products'],axis=0)
        assert np.isclose(1-num/den,cross['angular_deficit'])
        print('cross-estimates: k* %.3f, net %.6f, angular deficit %.5f'%(cross['cutoff'] or 0,cross['net'],cross['angular_deficit']))
        for h in r['half']:
            print('half shares',np.array(h['frac']),'Q13 %.4f cosine %.4f transfer %.6f'%(h['align'][0][2],h['cosine'],h['net']))
    print('PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--from-directory',type=Path)
    p.add_argument('--full',action='store_true')
    p.add_argument('--members',type=int,default=32)
    p.add_argument('--save',type=Path)
    p.add_argument('--steps',type=int,nargs='+',default=list(range(6,13)))
    args=p.parse_args()
    home=Path(__file__).resolve().parent
    assert args.members>=8 and args.members%4==0
    if args.full:
        with tempfile.TemporaryDirectory() as d:
            exe=Path(d)/'solve'
            subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',home/'ensemble.cpp','-o',exe,'-l:libfftw3f.so.3'],check=True)
            subprocess.run([exe,str(args.members)],cwd=d,check=True)
            data=analyse(Path(d),args.members,args.steps)
    elif args.from_directory:
        data=analyse(args.from_directory,args.members,args.steps)
    else:
        data=json.loads((home/'statistics.json').read_text())
    if args.save:args.save.write_text(json.dumps(data,default=lambda x:x.tolist(),indent=1)+'\n')
    display(data)
