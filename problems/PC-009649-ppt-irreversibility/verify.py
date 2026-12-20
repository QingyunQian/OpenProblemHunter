if not __debug__:
    raise SystemExit("Enable assertions")
from fractions import Fraction as Q
# S(rho) >= q log2(1/q) for orthogonal noise.
# q=2^-40, A=q(1+q), d+1<=32, ln2>2/3.
q=Q(1,2**40)
A=q*(1+q)
for d in range(2,32):
    c=(d+1)**2
    assert q<A*(1-A/c)
    assert q<=Q(1,d*d+1)
    assert 40*q-5*q-A*(51+Q(3,2))/2>8*q
print('d=2..31: gap > 8q at q=2^-40')
# d=2, noise |01><01| and z=9/40. X is real symmetric here.
# Use imaginary z instead. In the 01,10 subspace X=[[iz,1/2],[1/2,0]].
# Its right and left moduli have diagonal (1/2+z^2,1/2)/sqrt(1+z^2)
# and off-diagonal -/+ iz/(2 sqrt(1+z^2)).
z=Q(9,40);s=Q(41,40)
p=(Q(1,2)+z*z)/s;r=Q(1,2)/s;h=z/(2*s)
assert p*p+h*h==z*z+Q(1,4)and r*r+h*h==Q(1,4)and (p+r)*h==z/2
assert p*r-h*h>0 and Q(1,4)-h*h>0
# Verify L X = X R and X^* L^-1 X = R by multiplying out.
assert p-r==2*z*h
# Diagonal basis rephasing X = diag(i,1) T diag(1,-i)
# makes the Schur complement real.
def mul(a,b):return [[sum(x*y for x,y in zip(row,col))for col in zip(*b)]for row in a]
g=Q(1,2)
T=[[z,g],[g,0]]
L=[[p,h],[h,r]]
inv=[[r/(p*r-h*h),-h/(p*r-h*h)],[-h/(p*r-h*h),p/(p*r-h*h)]]
assert mul(T,mul(inv,T))==L
assert p+r==s and z!=0
print('Nonnormal sample: both moduli and their partial transposes positive')
