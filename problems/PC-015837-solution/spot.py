# SPDX-License-Identifier: Apache-2.0
"""Independent checks of dynamics, sampling and the spectral verifier."""
import os,sys
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
import contextlib
import io
import tempfile
import subprocess
import numpy as np
import waves

def direct(N,k,b,theta,state,mode,end):
    # Dense chirp transforms from completing the square, no FFT.
    psi,_,_,masks=waves.setup(N,k,b,theta,state)
    j=np.arange(N)
    J=np.exp(1j*np.pi*(j[:,None]-j[None,:])**2/N)/np.sqrt(N)
    x,y=[(j+v)/N for v in theta]
    V=(k*np.cos(2*np.pi*x[:,None])+.1*np.cos(2*np.pi*y[None,:])+.1*np.cos(2*np.pi*(x[:,None]+y[None,:])))
    A=np.exp(-1j*N*V/(2*np.pi))
    assert np.linalg.norm(J@J.conj().T-np.eye(N))<3e-12
    assert masks[0].sum()*4==N**2
    total=0.
    for l,r in zip(waves.steps,waves.steps[1:]):
        seq=[]
        for _ in range(l,r):
            psi=A*(J@psi@J.conj().T)
            p=np.abs(psi)**2
            seq.append([p[v].sum() for v in masks])
            if mode==1:
                total+=seq[-1][0]
                psi[masks[0]]=0
        norm=(abs(psi)**2).sum()
        assert abs(total+norm-1)<2e-9
        yield r,np.mean(seq,axis=0),norm
        if r==end:return

def dynamics():
    K,N=280,42
    tab=np.loadtxt('q28.dat',skiprows=1)
    for mode in [0,1]:
        for r,avg,norm in direct(N,.28,.9,(0,0),(0,0,0,0),mode,32768):
            row,=tab[(tab[:,0]==N)&(tab[:,5]==mode)&(tab[:,11]==r)]
            if mode==0:assert np.max(abs(row[15:18]-avg))<2e-9
            assert abs(row[20]-norm)<2e-9
    N=54
    theta=(.125,.72)
    off=(.0195,-.001,0,.012)
    for mode in [0,1]:
        other=waves.run(N,.29,256,.6,theta,mode,off)
        for row,(r,avg,norm) in zip(other,direct(N,.29,.6,theta,off,mode,256)):
            assert row[11]==r and abs(row[20]-norm)<3e-11
            if mode==0:assert max(abs(row[15:18]-avg))<3e-11
    print("Dense chirp checks: centered 32768 and displaced 256, closed and monitored")

def classical():
    # Uncentered q, updating each momentum directly as in the question.
    result=np.loadtxt(io.StringIO(subprocess.check_output(['./classical','0'],text=True)))
    x,y,p,q=.447,.549,.019,-.021
    t=2*np.pi
    assert result.shape==(6,4)
    for z in result:
        x=(x+p)%1
        y=(y-q)%1
        p=((p+(.29*np.sin(t*x)+.1*np.sin(t*(x+y)))/t+.5)%1)-.5
        q=((q+(.1*np.sin(t*y)+.1*np.sin(t*(x+y)))/t+.5)%1)-.5
        assert max(abs(z-[x-.5,y-.5,p,q]))<2e-14
    a=np.loadtxt(io.StringIO(subprocess.check_output(['./classical','280','4'],text=True)),skiprows=1)
    assert a.shape==(4,15)
    from reduce_data import rowstats
    for v in a:rowstats(v)
    small=np.loadtxt(io.StringIO(subprocess.check_output(['./flux','290','40000'],text=True)))
    assert small.shape==(13,4100) and abs(small[0,4:].sum()/40000-.75)<.02
    print("Classical, inverse-map and flux kernel checks passed")

def spectral(replay=True):
    c=np.loadtxt('cert2.dat',dtype=object,skiprows=1)
    pairs=[]
    for a in c:
        n,k,m,g,r,s,d,low,high,wl,wu,el,eu=map(int,a)
        assert m==n*n//2+2 and g>2*r>0 and 0<s<10**15 and 0<d<=10**24
        for i,j in [(low,high),(wl,wu),(el,eu)]:
            assert 0<=i<j<10**10
        pairs.append((n,k))
    if replay:
        assert pairs==[(n,k) for n in [42,54,70,90,98,126] for k in [280,290]]
    else:assert pairs[0]==(42,280)
    return list(map(int,c[0]))

def validate(replay=True):
    dynamics()
    c=spectral(replay)
    old=os.getcwd()
    try:
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            for file in ['verify','classical','flux','limit']:
                subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-ffp-contract=off','-O3',str(base/(file+'.cpp')),'-o',file if file!='limit' else 'mean'],check=True)
            classical()
            import limit
            limit.test()
            import certify
            with contextlib.redirect_stdout(io.StringIO()):
                row=certify.certify(42,280)
            assert row[:3]==c[:3] and row[6]>0
            for j in (7,9,11):
                assert max(row[j],c[j])<=min(row[j+1],c[j+1])
            print("Arb and integer residual replay: N=42 k=.28 passed")
    finally:os.chdir(old)
if __name__=='__main__':validate()
