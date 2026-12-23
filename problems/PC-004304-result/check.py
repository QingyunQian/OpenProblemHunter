def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
# Ball overlap integral, after scaling by r and dividing by pi.
check(Q(4,3)*(2-Q(3,4)*2+Q(1,16)*4)==1)
pi_upper=Q(22,7)
check(2*pi_upper*(pi_upper**2/2+2*pi_upper/3)<51)
for j in range(1,501):
    k=10*(j+3)
    check(Q(2,k)+Q(1,2*j)<Q(1,j))
for ell in range(1,80):
    check((2*ell+1)**3-(2*ell-1)**3==24*ell**2+2)
# Exhaust a toy pattern LP independently by a dual affine majorant.
items=[(0,0),(2,Q(3,4)),(4,1),(5,Q(1,2))]
budget=Q(1)
vertices=[bad for cost,bad in items if cost<=budget]
for x,a in items:
    for y,b in items:
        if x<budget<y: vertices.append((a*(y-budget)+b*(budget-x))/(y-x))
check(max(vertices)==Q(3,8))
check(all(bad<=Q(3,8)*cost for cost,bad in items))
print("overlap normalization, energy allowance, mesh margins, shells and toy LP passed")
