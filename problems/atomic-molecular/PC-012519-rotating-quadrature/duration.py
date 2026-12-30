from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,check_output
from math import sin,cos,pi
import numpy as np
def intensity(x):
    a=.95/4
    y=a*x
    f=sin(y)/y
    df=a*(cos(y)-f)/y
    return f**8+(4*f**3*df)**2
lo=1.e-8
hi=4
for _ in range(70):
    x=(lo+hi)/2
    if intensity(x)>.5:lo=x
    else:hi=x
print('sinc electric intensity FWHM / period',x/pi)
lo,hi=0.,4.
for _ in range(70):
    x=(lo+hi)/2
    y=x*.95/4
    if (sin(y)/y)**8>.5:lo=x
    else:hi=x
print('sinc vector potential intensity FWHM / period',x/pi)
with TemporaryDirectory() as folder:
    exe=str(Path(folder)/'dur')
    run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('duration.cpp')),'-o',exe],check=True)
    for line in check_output([exe],text=True).splitlines():
        width,nt,nr,*weights=map(float,line.split())
        angles=2*pi*np.arange(len(weights))/len(weights)
        coeff=abs(np.dot(weights,np.exp(1j*angles)))/sum(weights)
        print('nominal cycles, nt, nr, harmonic',width,nt,nr,coeff,flush=True)
