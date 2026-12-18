from itertools import product
from math import exp,isclose
from collections import defaultdict
rho=40*exp(-25/6)
if rho>=1:raise ArithmeticError
states=list(product((-1,1),repeat=2))
J=(.2,-.37,.43,-.1)
def edge(u,v,k):return J[k]*sum(x*y for x,y in zip(u,v))
def tile(u,v,k):
    return u[0]*u[1]+v[0]*v[1],exp(10*(sum(u)+sum(v))+edge(u,v,k))
A,B=defaultdict(float),defaultdict(float)
for a,b,c,d in product(states,repeat=4):
    i,x=tile(a,b,0)
    j,y=tile(c,d,1)
    A[i+j]+=x*y*exp(edge(a,c,2)+edge(b,d,3))
    w=(a,b,c,d)
    B[sum(u[0]*u[1] for u in w)]+=exp(sum(10*sum(s)+sum(J[k]*s[l]*s[r] for k,(l,r) in enumerate([(0,1),(2,3),(0,2),(1,3)])) for s in zip(*w)))
if A.keys()!=B.keys() or any(not isclose(A[i],B[i],rel_tol=1e-12) for i in A):raise ArithmeticError
print("rho",rho,"overlap sums",sorted(A))
