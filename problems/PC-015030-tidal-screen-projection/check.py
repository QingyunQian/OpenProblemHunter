from math import log
def basis(x):
    # Reduction-of-order integral via y=1/t
    a=x*x-1
    n=4096
    j=sum(((i+.5)/(n*x))**4/(1-((i+.5)/(n*x))**2)**3 for i in range(n))/(n*x)
    return a,-15*a*j
for x,y,z in ((4,6,7),(8,11,12)):
    a,b=basis(x);c,d=basis(y);g,h=basis(z)
    det=a*d-b*c
    if not det>0:raise ArithmeticError
    u,v=3*a-7*b,3*c-7*d
    e=(u*d-v*b)/det;q=(a*v-c*u)/det
    if abs(e-3)+abs(q+7)>1e-7:raise ArithmeticError
    print("determinant, E, Q, third-shell residual",det,e,q,g*(e-3)+h*(q+7))
