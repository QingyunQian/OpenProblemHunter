from scipy.optimize import linprog
import numpy as np
def bound(p,q):
    a,b=len(p),len(q)
    R=np.eye(a*b).reshape(a,b,-1)
    A=np.vstack([R.sum(axis=1),R.sum(axis=0)])
    B=np.vstack([(R/np.array(p)[:,None,None]).sum(axis=0),(R/np.array(q)[None,:,None]).sum(axis=1)])
    z=linprog(np.r_[np.zeros(a*b),1],A_ub=np.c_[B,-np.ones(a+b)],b_ub=np.zeros(a+b),A_eq=np.c_[A,np.zeros(a+b)],b_eq=np.r_[p,q])
    assert z.success
    return z.fun
for p,q in [([.5,.5],[1/3]*3),([.49,.49,.01,.01],[.5,.5])]:
    print(p,q,bound(p,q))
assert abs(bound([.5,.5],[.8,.2])-1.6)<1e-10
assert np.log(3)<np.log(4)-abs(np.log(2)+.8*np.log(.8)+.2*np.log(.2))
