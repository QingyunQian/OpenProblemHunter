"""Fig. 7, arXiv 2407.10815 page 9. Only five fully populated high-imbalance columns."""
import numpy as np
from scipy.optimize import linprog
c=np.array([.55,.65,.75,.85,.95])
p=np.arange(38,74,5)/100
x=np.array([[134,180,131,140,132],[122,122,134,133,138],[105,100,99,105,116],
[78,80,75,76,86],[46,60,59,69,69],[40,50,48,48,56],[62,50,46,45,50],[40,54,38,41,43]])/100
L=np.log((1+c)/(1-c))
print("low/high ratio",x[0]/x[-1])
print("difference divided by log imbalance",np.log(x[0]/x[-1])/L)
print("interval lo",np.log((x[0]-.005)/(x[-1]+.005))/L)
print("interval hi",np.log((x[0]+.005)/(x[-1]-.005))/L)
print("strict decreases",np.sum(np.diff(x,axis=0)<0,axis=0))
def fit(rows,law,mono):
    b=x[rows];m,n=b.shape
    A=np.zeros((m*n,n+m+1))
    for i in range(m):
        for j in range(n):
            A[i*n+j,j]=1.
            A[i*n+j,n+i]=law[j]
    W=np.vstack((A,-A))
    W[:,-1]=-1
    rhs=np.r_[np.log(b.ravel()+.005),-np.log(b.ravel()-.005)]
    if mono:
        order=np.zeros((m-1,n+m+1))
        order[:,n:n+m]=np.diff(np.eye(m),axis=0)
        W=np.vstack((W,order));rhs=np.r_[rhs,np.zeros(m-1)]
    obj=np.zeros(n+m+1);obj[-1]=1
    r=linprog(obj,A_ub=W,b_ub=rhs,bounds=[(None,None)]*n+[(0,None)]*(m+1))
    assert r.success
    print(len(rows),mono,'log error %.6f factor %.6f'%(r.fun,np.exp(r.fun)))
for rows in [list(range(8)),list(range(1,8))]:
    for h in (L,np.ones(5)):
        for mono in (False,True):fit(rows,h,mono)
