from math import exp,sqrt
p=.02
for t in [2,5,20,40]:
    q=.45*exp(-(t*.1)**2)+.53*exp(-(t*.3)**2)
    d=sqrt(q/(p+q))
    b=sqrt((1-p)/p)*exp(-.5*(t*.1)**2)
    if d>b+1e-13: raise ArithmeticError
    print("T %d distance %.9f bound %.9f"%(t,d,b))
# projected columns are (1,0),(.6,.8); G has eigenvalues 1.6,.4
a,b=1/sqrt(1.6),1/sqrt(.4)
u,v=(a+b)/2,(a-b)/2
x=(u+.6*v,.8*v)
y=(v+.6*u,.8*u)
def dot(x,y): return sum(i*j for i,j in zip(x,y))
if max(abs(dot(x,y)),abs(dot(x,x)-1),abs(dot(y,y)-1))>1e-13: raise ArithmeticError
print("same energy, projector responses %.6f %.6f"%(x[0]**2,y[0]**2))
