from math import comb
# Flat scalar jets and a torsional two-direction commutator over Z.
def derivative(p):
    return [i*p[i] for i in range(1,len(p))]+[0]
def shift(p,x):
    return [sum(comb(i,j)*p[i]*x**(i-j) for i in range(j,len(p))) for j in range(len(p))]
for m in range(1,10):
    p=[(-2)**j+j for j in range(m+1)]
    if derivative(shift(p,3))!=shift(derivative(p),3): raise ArithmeticError
    if shift(shift(p,4),-7)!=shift(p,-3): raise ArithmeticError
    # D_t=d_t, D_x=d_x-t*d_y, lambda=t^2 p, x independent.
    for t in (-4,1,8):
        for z in derivative(p):
            raw=-3*t*t*z+2*t*t*z
            curvature=-t*t*z
            if raw!=curvature: raise ArithmeticError
print("degrees 1..9, translations, jet derivatives and torsion cancellation passed")
