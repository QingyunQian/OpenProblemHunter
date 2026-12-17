"""Numerical diagnostics only. Reintegrate physical angles without reduced variables."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import scipy
print('NumPy',np.__version__,'SciPy',scipy.__version__)
def rhs(t,z):
    a=z[:3]
    return np.r_[z[3:],np.sin(a[None,:]-a[:,None]).sum(1)]
def event(i):
    return lambda t,z:np.sin((z[i]-z[(i+1)%3])/2)
def trial(y,p,q,d,k):
    init=[y/3,y/3,-2*y/3,p+q/3,-p+q/3,-2*q/3]
    z=solve_ivp(rhs,[0,10*d],init,method='DOP853',events=[event(i) for i in range(3)],
                atol=1e-11,rtol=1e-11,max_step=.1)
    if not z.success:raise ArithmeticError
    times=sorted((abs(s),str(i+1)) for i,row in enumerate(z.t_events) for s in row if abs(s)>1.e-9)
    return ''.join(c for t,c in times[:k])
seeds=Path(__file__).with_name('seeds.txt').read_text().splitlines()
for line in seeds:
    n,y,q,w=line.split()
    n=int(n);y=int(y)/100000;q=int(q)/100000
    p=np.sqrt(3.5+2*np.cos(y)-q*q/3)
    a=trial(y,p,q,-1,(n-1)//2)[::-1]+'1'+trial(y,p,q,1,n//2)
    if a!=w:raise ArithmeticError((line,a))
print('PASS independent physical-coordinate simulations',len(seeds))
