from math import comb,exp
from fractions import Fraction as F
N=400
for k in (F(2),F(1,2)):
    for T in (F(9,20),F(11,20)):
        K=1+k
        J=1/K
        c=K-1/T
        if (c>0)!=(k==2) or 2*(1+K)<=c:
            raise ArithmeticError
        # Direct evaluation for orientation, no Monte Carlo.
        xs=[(2*i-N)/N for i in range(N+1)]
        w=[comb(N,i)*exp(float(J/T)*N*(x*x-1)/2) for i,x in enumerate(xs)]
        y=sum(a*x*x for a,x in zip(w,xs))/sum(w)
        if (k==2 and y>.03) or (k!=2 and y<.3):
            raise ArithmeticError
        print("loading",k,"temperature",T,"cubic constant",c,"mean square %.6f"%y)
