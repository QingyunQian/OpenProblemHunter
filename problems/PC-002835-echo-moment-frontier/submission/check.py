import numpy as np
from scipy.optimize import linprog
for n in (100,500,2000):
    u=(np.arange(n)+.5)/n
    r=linprog(-np.maximum(.5-u,0)/n,A_eq=[u**k for k in range(4)],b_eq=np.zeros(4),bounds=(-1,1))
    assert r.success
    print(n,-r.fun)
    assert abs(-r.fun-(np.sqrt(5)-2)/16)<2/n**2
A=2*9.274e-24*1e4/(1.2e8*1.66054e-27)
print(A,A*1e-4*(np.sqrt(5)-2)/16)
