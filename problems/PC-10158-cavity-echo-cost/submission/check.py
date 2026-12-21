from scipy.optimize import linprog
import numpy as np
for m in range(2,18):
    x=np.linspace(-1,1,m+1)
    for b in (.2,.5,.73,1.):
        t=min([1/b,1/b**2]+[(1/m+a*c)/den for a,c in zip(x,x[1:]) if (den:=b*(a+c)-(m-1)*b*b/m)>1e-10])
        A=np.array([np.r_[x*0+1,0],np.r_[x,-b],np.r_[x*x,-(m-1)*b*b/m]])
        r=linprog(np.r_[x*0,-1],A_eq=A,b_eq=[1,0,1/m])
        assert r.success and abs(t+r.fun)<1e-8
        if b==.5 and m<=6:print(m,b,t)
