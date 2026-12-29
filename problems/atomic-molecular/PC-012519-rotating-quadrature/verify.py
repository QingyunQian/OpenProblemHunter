# SPDX-License-Identifier: Apache-2.0
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

if '--full' in sys.argv:
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'sfa'
        subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno',str(Path(__file__).with_name('sfa.cpp')),'-o',p],check=True)
        data=subprocess.check_output([p],text=True).splitlines()
else:
    data=Path(__file__).with_name('sfa.txt').read_text().splitlines()
def inspect(line):
    n,F,d,*w=map(float,line.split())
    a=np.arange(len(w))*2*np.pi/len(w)
    z=-np.exp(1j*(a-d))
    w=np.asarray(w)
    h=np.dot(w,z)/w.sum()
    r=np.sqrt(np.dot(w,z.imag**2)/w.sum())/abs(h)
    print('%4d  %.4f  %+.3f  %.7g  %.7f  %.2e  %.5f'%(n,F,d,w.sum(),abs(h),np.angle(h),r))
    assert abs(np.angle(h))<.0001 and h.real>.05 and min(w)>=0
    return F,w.sum(),abs(h),r
print('nt   F   delta   yield [arb]   |harmonic|   angle error [rad]   angle sd * sqrt(N)')
r=np.array([inspect(line) for line in data])
coarse=r[[0,5,10]]
fine=r[-3:]
print('max fractional change in yield and harmonic',np.max(abs(fine[:,1:3]/coarse[:,1:3]-1),axis=0))
assert np.allclose(fine[:,1:3],coarse[:,1:3],rtol=.02,atol=0.)
assert np.all(np.diff(r[:11,1])>0)
print('nominal N for angle sd of 0.026',int(np.ceil((r[5,3]/.026)**2)))
# Independent per-angle Poisson counts for a prescribed mean number at F0.
# Linear interpolation of histograms, then angular interpolation onto fixed detector bins.
H=np.array([list(map(float,line.split()[3:])) for line in data[:11]])
H/=H[5].sum()
grid=r[:11,0]/.055
q=-np.exp(2j*np.pi*np.arange(H.shape[1])/H.shape[1])
rng=np.random.default_rng(7039498)
N=30000
x0,y0=rng.normal(size=(2,N))
for sx,sy in [(.026,0.),(0.,.026),(.026,.026),(.026,.004),(.004,.026)]:
    x=sx*x0
    y=sy*y0
    R=np.hypot(1+x,y)
    ok=(R>=grid[0])&(R<=grid[-1])
    x=x[ok]
    y=y[ok]
    R=R[ok]
    u=(1+x+1j*y)/R
    i=np.clip(np.searchsorted(grid,R)-1,0,len(grid)-2)
    f=((R-grid[i])/(grid[i+1]-grid[i]))[:,None]
    means=(1-f)*H[i]+f*H[i+1]
    pos=np.arange(len(q))[None,:]-np.angle(u)[:,None]*len(q)/(2*np.pi)
    k=np.floor(pos).astype(int)
    a=pos-k
    means=(1-a)*np.take_along_axis(means,k%len(q),axis=1)+a*np.take_along_axis(means,(k+1)%len(q),axis=1)
    z=means@q
    assert np.max(abs(np.sin(np.angle(z))*R-y))<.00003
    for n in (1000,10000):
        counts=rng.poisson(means*n)
        measured=counts@q
        r_est=np.interp(counts.sum(1)/n,H.sum(1),grid)
        xy=r_est*measured/abs(measured)-1
        def corr(a,b):return np.corrcoef(a,b)[0,1] if np.std(b)>0 else np.nan
        print('sx=%.3f sy=%.3f n=%5d kept=%d yrms=%.5f yerr=%.5f corr(Yhat,Y)=%.4f corr(Yhat,X)=%+.4f corr(Xhat,X)=%.4f'%(
              sx,sy,n,len(x),np.std(xy.imag),np.sqrt(np.mean((y-xy.imag)**2)),
              corr(xy.imag,y),corr(xy.imag,x),corr(xy.real,x)))
        if sx: assert abs(corr(xy.imag,x))<.04
        if sy==.026 and n==10000: assert corr(xy.imag,y)>.50
print('PASS')
