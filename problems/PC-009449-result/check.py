def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
# First-order generator in q_A, q_B, v_A, v_B order, g=2.
def A(x,p):
    a,b,c,d=x
    return (c,d,-a+2*b,p*a-b)
def shift(x,y):return tuple(a+y*b for a,b in zip(A(x,0),x))
v=(1,0,-1j,0)
w=(0,-1j,1,-1)
check(shift(v,1j)==(0,)*4 and shift(w,1j)==v)
for h in (Q(1,100),Q(1,10),Q(1,2)):
    for t in (h,-h):
        x=(1,t/2,0,0)
        check(A(A(x,h*h/2),h*h/2)==tuple(-(1-t)*v for v in x))
print("Jordan pair and six split eigenvalues checked")
