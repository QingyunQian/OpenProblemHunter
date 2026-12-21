from scipy.optimize import linprog
import numpy as np
from itertools import product
# Direct LP over product signs and clean correct-branch masks
cols=[(s,m) for s in product((-1,1),repeat=3) if np.prod(s)==-1 for m in product((0,1),repeat=3)]
for r,z in [([.98,1,1.02],.04),([.7,.8,.95],.2),([1,1,1],0),([1,.91,.92],.17)]:
    r=np.array(r)
    q=r*(1-z)
    cost=[sum(m[i]/r[i] for i in range(3) if s[i]<0) for s,m in cols]
    res=linprog(cost,A_eq=np.array([[1,*m] for s,m in cols]).T,b_eq=[1,*q])
    assert res.success and abs(res.fun-max(0,sum(q)-2)/max(r))<1e-10
    print(r,z,3-2*res.fun)
