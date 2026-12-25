def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,cos,sin,sqrt
c=3*2.6e16/6.42121e14
v=1e-4
for name,h,x in [('XX-YY',c,7.8e-21),('XY',2*c,3.9e-21),('XZ',2*c,9.3e-21),('YZ',2*c,8.9e-21),('TX',2*c*v,8.4e-17),('TY',2*c*v,8.5e-17),('TZ',2*c*v,1.6e-16)]:
    print(name,'fractional %.6g'%(h*x))
print('TT semiannual gain %.6g'%(c*4*v*v/3))
# Independent tetrad boost and harmonic fits, full symmetric spatial indices.
from itertools import product
u=[.13,-.24,.17]
w=1.9
D=[[.2,-.18,.11],[-.18,-.31,.08],[.11,.08,.11]]
I=range(3)
def sample(t,m):
    V=[m*cos(t),m*sin(t),0]
    g=1/sqrt(1-m*m)
    L=[[g*V[i]]+[int(i==j)+(g-1)*V[i]*V[j]/m**2 for j in I] for i in I]
    C=[[w]+u]+[[u[i]]+[D[i][j]+int(i==j)*w/3 for j in I] for i in I]
    B=[[sum(L[i][a]*L[j][b]*C[a][b] for a,b in product(range(4),repeat=2))for j in I] for i in I]
    return B[0][1],B[0][2],B[0][0]-B[1][1]
for m in [.002,.001]:
    xs=[2*pi*j/128 for j in range(128)]
    Ys=[sample(t,m) for t in xs]
    def coef(j,func):return sum(y[j]*func(x)for x,y in zip(xs,Ys))/64
    estim=[coef(0,sin)/m,coef(0,cos)/m,coef(1,cos)/m]
    test=coef(2,lambda t:cos(2*t))/m**2-(D[0][0]+D[1][1])/2
    check(max(abs(a-b) for a,b in zip(u,estim))<2*m*m)
    check(abs(test-4*w/3)<4*m*m)
    print('boost',m,'TT combination %.7f'%test)
