import numpy as np
from scipy.linalg import eigh_tridiagonal
from verify_all import calibrate_V_IB
g=calibrate_V_IB(.05)
for length in (80,160,320):
    for n in (50,100,200):
        x=np.arange(1,length*n)/n
        diagonal=n*n+.5*g*np.exp(-x*x)
        off=np.full(len(x)-1,-.5*n*n)
        y=eigh_tridiagonal(diagonal,off,eigvals_only=True,select='i',select_range=(0,0))[0]
        print(length,1/n,'%.10f'%y)
