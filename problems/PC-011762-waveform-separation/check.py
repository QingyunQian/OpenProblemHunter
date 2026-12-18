from statistics import NormalDist
from itertools import permutations
N=NormalDist()
L,K,M=10000,200,400
alpha,beta=.01,.1
q=N.inv_cdf(1-alpha/(L*K))
c=q+N.inv_cdf(1-beta/M)
if L*K*(1-N.cdf(q))>alpha+1e-8: raise ArithmeticError
for eta in (.05,.1,.3):
    print("eta",eta,"fractional error",.02,"sufficient SNR",round(c/(eta-.02),3))
for values in [(1,2,3,4,5,6),(1,2,2,4,5,5)]:
    p=[(1+sum(t>=u[0] for t in u[1:]))/6 for u in permutations(values)]
    if any(sum(v<=k/6 for v in p)*6>k*len(p) for k in range(7)): raise ArithmeticError
    print("calibrated rank probabilities",sorted(set(p)))
