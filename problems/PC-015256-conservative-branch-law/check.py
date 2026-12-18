from fractions import Fraction as Q
# Real two-dimensional compressed operators with unequal diagonals and interference.
def ep(x,y):
    return 3*x*x+5*y*y+2*x*y, -x*x+2*y*y+x*y


e0,p0=ep(Q(3,5),Q(4,5))
k0=Q(1,3)
for i in range(101):
    t=Q(i,100)
    x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
    e,p=ep(x,y)
    k=k0+p0-p
    occupation=20+e0-e+(k0*k0-k*k)/4
    if x*x+y*y!=1 or p+k!=p0+k0 or occupation<=0 or e+k*k/4+occupation!=e0+k0*k0/4+20:
        raise ArithmeticError
print("both totals and positive reserve on 101 rational superpositions including endpoints")
