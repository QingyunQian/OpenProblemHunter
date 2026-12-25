def check(value):
    if not value: raise ArithmeticError("test failed")

def check_branch():
    # Sum the two Bell contractions on basis inputs, retaining a reference index.
    M=[[2+1j,3-4j],[1j,2-2j]]
    for i,j in product(range(2),repeat=2):
        linked=sum(M[i][k]*(k==l)*(l==j) for k,l in product(range(2),repeat=2))/2
        check(linked==M[i][j]/2)
from itertools import product,combinations
from fractions import Fraction as F
check_branch()
for q in range(1,5):
    m=q-1
    d=2**m
    # one-hot data flag under address x. Count query sets distinguishing all zero-rejection strings
    for x in range(d):
        good=[]
        for indices in combinations(range(m+d),q):
            if m+x not in indices: continue
            if any(y!=x and all(i>=m or ((x^y)>>i)&1==0 for i in indices) for y in range(d)): continue
            good.append(indices)
        check(good==[tuple(range(m))+(m+x,)])
    print('pointer q',q,'retention',F(1,d))
def ratio(m,z):
    # (sin(m theta)/sin(theta))^2 for z = sin^2 theta
    p,q=1,3-4*z
    for _ in range(3,m,2):
        p,q=q,(2-4*z)*q-p
    return q*q
for m,p in [(3,F(1,4)),(5,F(95,1000)),(7,F(49,1000)),(11,F(20,1000))]:
    grid=[p*i/512 for i in range(513)]
    rr=[ratio(m,x) for x in grid]
    check(all(a>=b for a,b in zip(rr,rr[1:])))
    check(F(999,1000)<rr[-1]*p<=1)
    print('odd degree',m,'samples',len(grid))
