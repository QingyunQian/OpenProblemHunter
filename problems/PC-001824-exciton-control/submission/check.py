import numpy as np
from scipy.optimize import linprog
l,h=.8,1.2
r=(1-l)/(h-l)
for u in (.1,.3,.5,.9):
    for v in (.1,.3,.5,.9):
        a=min(u,1-v)
        d=u-v
        B=l*d+(h-l)*(min(r,a)-max(0,r+a-d-1))
        I=np.eye(4)
        A=np.block([[l*I,-I],[-h*I,I]])
        R=np.array([[1,1,1,1],[0,0,1,1],[0,1,0,1]])
        E=np.vstack((np.c_[R,R*0],[0]*4+[1]*4))
        ans=linprog([0]*4+[0,1,-1,0],A_ub=A,b_ub=np.zeros(8),A_eq=E,b_eq=[1,u,v,1])
        assert ans.success and abs(B+ans.fun)<1e-9
        if u==v:print(u,B)
