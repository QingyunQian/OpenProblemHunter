# SPDX-License-Identifier: Apache-2.0
"""Response model and PC-3750 data audit. Optional Cambridge archive argument."""
import hashlib
import io
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

source = Path(__file__).resolve().with_name('spectra.dat')
hc = 1239841.98
if len(sys.argv)>1:
    raw=Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='5b0deedd5b1925243006c1c1337f65289bec68c1eb055db7c1eba83faeadf475'
    z=ZipFile(io.BytesIO(raw))
    def get(name):
        key,=[n for n in z.namelist() if name in n]
        return np.loadtxt(io.BytesIO(z.read(key)),skiprows=1).T
    a,b=get("Fig1c_absorption")
    m=(a>550)&(a<725)
    u,v=get("Fig1c_emission")
    print('absorption, emission maxima (nm)',a[m][b[m].argmax()],u[v.argmax()])
    w,*y=get("Fig3a_pl_evolution")
    i=np.where((w>=672)&(w<=779))[0][::5]
    data=np.c_[w[i],np.interp(w[i],u[::-1],v[::-1]),np.array(y).T[i]]
    np.savetxt("spectra.dat",data,fmt="%.10g",header="Ojambati et al. Cambridge 10.17863/CAM.35395 CC BY 4.0. lambda_nm solution PL0 5 15 25 55 65 70 80 90 105 120 150s")
    source=Path('spectra.dat')
w,S,*y=np.loadtxt(source).T
y=np.array(y)
t=np.array([0,5,15,25,55,65,70,80,90,105,120,150])
E=hc/w
print('solution midpoint energy - 1625 cm^-1 (meV)',hc*.5*(1/646.65+1/667.6686)-.1625*hc/1000)

def line(p):
    X,g,k,h,u,v=p[:6]
    c=p[6]-np.cumsum(np.r_[0.,p[7:]])
    A=E-c[:,None]+.5j*k
    B=E-X+.5j*h
    spec=((E-X+u)**2+(h/2)**2+v**2)/(w**2*abs(A*B-g*g)**2)
    return c,spec

def profile(F,obs,train):
    def centered(x):
        return x-x[:,train].mean(1)[:,None]
    F= centered(F)
    Y=centered(obs)
    Y/=np.linalg.norm(Y[:,train],axis=1)[:,None]
    coeff=(Y[:,train]*F[:,train]).sum(1)/(F[:,train]**2).sum(1)
    return Y-coeff.clip(min=0)[:,None]*F

train=np.arange(0,len(w),2)
test=np.arange(1,len(w),2)

def r2(Y,F):
    a=profile(F,Y,train)
    z=Y-Y[:,train].mean(1)[:,None]
    return 1-(a[:,test]**2).sum(1)*(z[:,train]**2).sum(1)/(z[:,test]**2).sum(1)

def fit(job):
    # X,g or intensity ratio,k,h,c0,nine red shifts
    def spec(p):
        X,g,k,h=p[:4]
        c=p[4]-np.cumsum(np.r_[0.,p[5:]])
        A=E-c[:,None]+.5j*k
        B=E-X+.5j*h
        if job=='molecular':F=1/(w**2*abs(A*B-g*g)**2)
        else:F=(1/abs(A)**2+g/abs(B)**2)/w**2
        return c,F
    lo=[1685,25 if job=='molecular' else 0,60,30,1675]+[0]*9
    hi=[1715,35 if job=='molecular' else 40,130,110,1705]+[30]*9
    def fun(p):
        return profile(spec(p)[1],y[2:],train)[:,train].ravel()
    r=min([least_squares(fun,[1697,g,120,71,1699,29,14,1,4,1,1,1,19,1],bounds=(lo,hi),max_nfev=400) for g in ([26,32,34] if job=='molecular' else [.2,1.,3.])],key=lambda x:x.cost)
    print(job,r.status,r.cost,r.x[:4])
    c,F=spec(r.x)
    print('cavity',np.round(c,2))
    print('scores',np.round(r2(y[2:],F),4),'mean',r2(y[2:],F).mean())
    for i,f in enumerate(F):print(t[i+2],np.round(w[find_peaks(f,prominence=.018*np.ptp(f))[0]],2))
fit('molecular')
fit('uncoupled')
