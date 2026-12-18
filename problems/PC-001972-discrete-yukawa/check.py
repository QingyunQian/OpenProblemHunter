from fractions import Fraction as F
from math import comb
N,n=13,60
vectors=[]
# Kets stored as an unnormalized direction. Only even moments enter.
for k in range(15):
    x,y=100,k
    vectors.extend([(x,y),(x-y,x+y),(-y,x),(-x-y,x-y)])
if len(vectors)!=n: raise ArithmeticError("count")
for i,(x,y) in enumerate(vectors):
    for u,v in vectors[:i]:
        if x*v==u*y: raise ArithmeticError("stabilizer")
for m,expect in [(2,[30,0,30]),(4,[F(45,2),0,45,0,F(45,2)])]:
    coeff=[comb(m,h)*sum(F(x**(m-h)*y**h,(x*x+y*y)**(m//2)) for x,y in vectors) for h in range(m+1)]
    if coeff!=expect: raise ArithmeticError(coeff)
    print("moment",m,*coeff)
V=F(N-1,2)
A=N-2
r=6*V/(3+F(N*n,2))
b0=F(11*A-2*n,3)
b1=F(34*A*A,3)-(2*V+F(10*A,3))*n
alpha=-b0/(b1+n*r)
if b1!=F(-4646,3) or b0!=F(1,3): raise ArithmeticError((b0,b1))
if b0+b1*alpha+n*alpha*r or (3+N*n//2)*alpha*r-6*V*alpha: raise ArithmeticError("beta")
if not 0<A*alpha<F(1,100) or not 0<N*n*r*alpha<F(1,50): raise ArithmeticError("control")
print("b0 b1 r alpha",b0,b1,r,alpha)
print("CA alpha, N n r alpha",float(A*alpha),float(N*n*r*alpha))
print("distinct lines",n,"continuous stabilizer dimension",0)
