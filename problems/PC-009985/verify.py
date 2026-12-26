"""Exact constants, interval and endpoint tests for the analytic reduction."""
from fractions import Fraction as F
from itertools import product

for k,b in [(4,12),(8,16),(16,20)]:
    small2=F(1,2**b)
    bound=(1+(k-1)*F(1,2**(b//2)))**2/k
    trials=0
    for pad in [0,1,9,40]:
        R=[1]
        for j in range(1,k):
            R.append(R[-1]*2**(2*b+pad+j))
        eps=[None]+[F(1,r*2**(2*b)) for r in R[:-1]]
        cuts=[2**b*r for r in R]
        for i in range(k+1):
            lo=1 if i==0 else cuts[i-1]+1
            hi=cuts[i] if i<k else None
            for j in range(k):
                if j<i and F(R[j],lo)>small2: raise ArithmeticError
                if j>i and hi*eps[j]>small2: raise ArithmeticError
                trials+=1
        if 1-sum(eps[1:])<=F(2,3):raise ArithmeticError
    if bound>=F(1,3):raise ArithmeticError
    print(k,b,"soundness <=",bound,"interval comparisons",trials)
# Tensor of three two-bit classical basis states, superposed with
# branch tags. Each input routes bijectively within every branch.
for j in range(4):
    def route(u):
        left=list(u);right=[0]*3
        if j:
            right[j-1]=left[2*j-1]
            left[2*j-1]=0
        return tuple(left),tuple(right)
    if len({route(u) for u in product(range(2),repeat=6)})!=64:raise ArithmeticError
print("routing isometries",4)
