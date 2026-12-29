# SPDX-License-Identifier: Apache-2.0
"""Rational certificate for a lossy overlap sorter and direct imaging."""
from fractions import Fraction as Q

def upper(x,t):
    assert t>0 and x>=0 and t*t>=x
    return t

# Machin's identity with alternating-series bounds (radians).
def atan(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))

lo=16*atan(Q(1,5),8)-4*atan(Q(1,239),7)
hi=16*atan(Q(1,5),7)-4*atan(Q(1,239),8)
assert Q('3.14159')<lo<hi<Q('3.14160')
lo,hi=Q('3.14159'),Q('3.14160')
a,b=Q('0.0005'),Q('0.001')
N=10**11
w=b-a
eta=Q('.60')
pi2=hi*hi
L=hi/2
H=upper(pi2*pi2/8,Q("3.49"))
t=b/2
F=(upper(hi*t*L*H,Q('.093'))+2*t*H)**2
B=1/(N*F+4*pi2/(w*w))
# Centroid marginal density: strip |u|<=.5, other coordinate <=.0505.
radius2=Q(1,12)+Q('.0505')**2
assert 1-pi2*(Q(1,4)+Q(".0505")**2)/8>0
lower=lo/4*(1-pi2*radius2/8)**2
m=Q('.60')
assert lower>m
n=N*Q('.16')
prob=Q(1,10**15)
# Each exponent exceeds 100, so exp(-x)< 2^-100.
assert N*Q('.20')*Q('.20')**2/2>100
assert 2*n*m*m*Q('.05')**2>100 and 5*Q(1,2**100)<prob
# L2 norm of residual squared radius, including registration bias
E2=4/(2*n*m*m)
D=Q('.00002')**2*2
U=2*E2+2*D
# alpha is the dark transmission coefficient per squared separation.
area=Q(2,3)-upper(Q(3),Q('1.733'))/(2*lo)
coefficient=1/(1+pi2/4)
alpha=Q(3,8)*N*eta*2*area*coefficient*lo**2/8
epsilon=Q('.005')
D0=1500
Derr=20
var=((1+epsilon)*(b*b+4*U)+(D0+Derr)/alpha)/alpha
bias=epsilon*b*b+(1+epsilon)*(pi2*b**4/48+4*U)+Derr/alpha
risk=(var+bias**2)/(4*a*a)+w*w*prob
for name,x in [('direct FI upper',F),('direct minimax lower',B),
               ('marginal density lower',lower),('L2 squared centroid error upper',U),
               ('dark slope lower',alpha),('squared-distance variance upper',var),
               ('squared-distance bias L2 upper',bias),
               ('separation MSE upper',risk),('risk / direct lower upper',risk/B)]:
    print(name,'%.11g'%float(x))
assert risk<B
