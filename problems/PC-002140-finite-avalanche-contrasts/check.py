from math import exp,log
from fractions import Fraction as Q
n=1024
eta=1/50
x=.26*eta*n
errors=[exp(-2*512*.11**2),exp(-2*128*.48**2),
        n*exp(-(x-log(3)-eta)**2/(2*n*eta**2)),
        exp(-2048*(.02*log(2)-.01)),exp(-4096*.09**2)]
print("union bound %.9f"%sum(errors))
if sum(errors)>=.001:
    raise ArithmeticError
for w in range(1,65):
    widths=[w-1+a+b for a in (0,1) for b in (0,1)]
    if sum(widths)!=4*w or widths.count(w)!=2:
        raise ArithmeticError
for p in [Q(1,4),Q(1,2),Q(3,4)]:
    if p*p/((1-p)**2)!=(p/(1-p))**2:
        raise ArithmeticError
print("all 64 baseline width kernels checked")
