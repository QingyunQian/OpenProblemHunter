"""Optional discovery program. Only check.py and boxes.json.gz are needed for proof."""
from check import *
import numpy as np, scipy, sys
from scipy.optimize import linprog
def solve(key,n):
    L,i,j,a,b=key
    cells=list(boxes(key,n))
    I,J,_,p,r,l,u=np.array(cells).T
    N=len(I)
    mt=np.array([np.ones(N),(I+.5)*min(4,500/b)/n,(J+.5)*min(i+1,5)/n])
    bounds=np.column_stack([np.zeros(2*N),np.r_[p,r]*.999/W])
    rows=[]
    for h,s in [(a,1),(a,-1),(b,1),(b,-1)]:
        v=np.array([h/100,1,h/100])/L
        ll,uu=(l,u) if s==1 else (-u,-l)
        res=linprog(np.r_[-ll,uu]/Q,A_eq=np.column_stack([mt,-mt]),b_eq=v,bounds=bounds,method="highs",options={"primal_feasibility_tolerance":1e-10})
        if not res.success or res.fun>=-1e-8:return
        rows.append(np.rint((res.x[:N]-res.x[N:])*W).astype(np.int64).tolist())
    try:verify(key,n,rows)
    except (AssertionError,StopIteration):return
    return rows
def create(key):
    for n in (8,10,12,15,18,22,26,30,34):
        rows=solve(key,n)
        if rows:
            return n,rows
    raise ArithmeticError(key)
print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__)
policies=[]
for key in cases():
    n,rows=create(key)
    policies.append([n,rows])
    if key[-1]==244:print(key[:3], [v[0] for v in policies[-13:]],flush=True)
with gzip.open("boxes.json.gz","wt") as f:json.dump(policies,f,separators=(',',':'))

