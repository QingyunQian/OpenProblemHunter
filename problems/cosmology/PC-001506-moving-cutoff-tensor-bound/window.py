"""Leading-order pivot normalization. All scales in reduced Planck units."""
from math import exp,log,sqrt,pi,expm1
from scipy.optimize import brentq
N=50.
cap=.3
A=2.1e-9
def J(b):
    return -expm1(-b*N)/b if b else N
for alpha in (.5,1.):
    for scale in (.001,.01):
        for b in (0.,.02,.05):
            def residual(y):
                return log(2*pi*sqrt(A)*y/scale)+alpha*y*J(b)-.5*y*y*J(2*b)
            y=cap if residual(cap)<=0 else brentq(residual,1.e-12,cap)
            print('alpha %.1f scale %.3f rate %.2f speed %.6f r %.6f excursion %.5f'%(alpha,scale,b,y,8*y*y,y*J(b)))
