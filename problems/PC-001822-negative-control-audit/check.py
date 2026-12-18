from fractions import Fraction as Q
from itertools import product
for a,b,c in product((-1,1),repeat=3):
    if a*b+b*c-a*c>1 or sum(s*b*int(a==s) for s in (-1,1))!=a*b:
        raise ArithmeticError
w=Q(1,100)
h=Q(1,1000)
excess=Q(1,2)-3*(w+2*h*(Q(44,21)+w))
M=2+2/(4*h*w)
m=10**10
e=Q(1,10**12)
u=v=Q(1,1000)
if not (excess>Q(45,100) and M<224**2 and 224**2*e<Q(1,4000)**2):
    raise ArithmeticError
total=3*(Q(2*224+4,10**5)+Q(2,4000)+2*u+v)
if not (total<Q(3,100) and 6*Q(1,2)**10<Q(1,100)):
    raise ArithmeticError
print("ideal zero audit difference, m=10^10 per group, k=81")
print("quantum excess lower",excess,"audit allowance upper",total)
