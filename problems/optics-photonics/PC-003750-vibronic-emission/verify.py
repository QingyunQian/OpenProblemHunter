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

def fun(p):
    c,F=line(p)
    residual=profile(F,y[2:],train)
    return residual[:,train].ravel()
start=[1697,32,129,71,6,46,1699,29,14,1,4,1,1,1,19,1]
lo=[1685,25,60,30,-80,0,1675]+[0]*9
hi=[1715,35,130,110,80,120,1705]+[30]*9
res=least_squares(fun,start,bounds=(lo,hi),max_nfev=180)
X,g,k,h,u,v=res.x[:6]
c,F=line(res.x)
print('fitted shared X,g,k,h,u,v',res.x[:6])
print('resonant pole splitting',2*np.sqrt(g**2-(k-h)**2/16))
print('cavity centers',np.round(c,2))
print('pump I_x/I_c and normalized correlation',(u*u+v*v)/g**2,u/np.hypot(u,v))

def r2(Y,F):
    a=profile(F,Y,train)
    z=Y-Y[:,train].mean(1)[:,None]
    return 1-(a[:,test]**2).sum(1)*(z[:,train]**2).sum(1)/(z[:,test]**2).sum(1)
def filt(q):
    return S/((E-q[:,None])**2+(k/2)**2)
a=least_squares(lambda q:profile(filt(q),y,train)[:,train].ravel(),
                np.r_[1698,1698,c],bounds=(1550,1800))
G=filt(a.x)
scores=r2(y[2:],F)
print('heldout R^2 filter',np.round(r2(y,G),4))
print('heldout R^2 coupled',np.round(scores,4))
print('mean heldout R^2, coupled and filter at 15-150 s',scores.mean(),r2(y,G)[2:].mean())
print('times, observed and fitted maxima, nm')
for i in range(12):
    def peaks(f):
        return w[find_peaks(f,prominence=.018*np.ptp(f))[0]]
    print(t[i],np.round(peaks(y[i]),2),np.round(peaks(G[i] if i<2 else F[i-2]),2))
# Pass a fixed amount of pump through competing decay rates in two
# upstream states, with full arrival probability to the bright state.
for r in [1.e-3,1.,1.e3]:
    rates=np.array([r,1.])
    exposure=np.array([.4,.6])/rates
    assert np.isclose(rates@exposure,1.)
print("identical integrated bright-state feed over six orders of rate ratio")

# Independent reservoirs with a changing intensity ratio and no correlation.
# The second width cap also allows a solution without pole splitting.
def variable(p):
    X,g,k,h=p[:4]
    v=p[4:14,None]
    c=p[14]-np.cumsum(np.r_[0.,p[15:]])
    A=E-c[:,None]+.5j*k
    B=E-X+.5j*h
    return c,((E-X)**2+(h/2)**2+v**2)/(w**2*abs(A*B-g*g)**2)

def obj(p):
    c,F=variable(p)
    return profile(F,y[2:],train)[:,train].ravel()

for kg in [130.,210.]:
    x0=[1697,31,120,65]+[38]*10+[1700,21,9,1,4,1,1,1,16,2]
    lower=[1685,25,60,30]+[0]*10+[1675]+[0]*9
    upper=[1715,35,kg,110]+[200]*10+[1705]+[60]*9
    res=least_squares(obj,x0,bounds=(lower,upper),max_nfev=160)
    C,F=variable(res.x)
    X,g,k,h=res.x[:4]
    print('variable intensity, width cap',kg)
    print('X,g,k,h, ten source parameters v',np.round(res.x[:14],4))
    print('cavity centers',np.round(C,3))
    print('resonant real pole gap',2*np.sqrt(max(0,g*g-(k-h)**2/16)))
    print('heldout scores',np.round(r2(y[2:],F),4),np.mean(r2(y[2:],F)))
    for i in range(10):
        print(t[i+2],np.round(w[find_peaks(F[i],prominence=.018*np.ptp(F[i]))[0]],2))
    # Confirm the spectrum directly using the complex inverse on each bin.
    for i,c in enumerate(C):
        H=np.array([[c-1j*k/2,g],[g,X-1j*h/2]])
        V=np.array([[1,0],[0,(res.x[i+4]/g)**2]])
        G=np.linalg.inv(E[:,None,None]*np.eye(2)-H)
        power=(G@V@G.conj().transpose(0,2,1))[:,0,0].real
        np.testing.assert_allclose(F[i]*w**2,power,rtol=2.e-12)
    assert np.mean(r2(y[2:],F))>.94
