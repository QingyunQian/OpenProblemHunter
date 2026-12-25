def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos,sin,tanh,pi,exp,sqrt
def U(x,y):return .5*(x*x+y*y)+2*exp(-x*x)+.5*cos(y)
def grad(x,y):return x*(1-4*exp(-x*x)),y-.5*sin(y)
x,y,p,v=.4,-.7,.9,.6
a,b=grad(x,y)
c=1+(8*x*x-4)*exp(-x*x);d=1-.5*cos(y)
t3=(24*x-16*x**3)*exp(-x*x)*p**3+.5*sin(y)*v**3
def w(x):
 t=pi/4*tanh(x)
 return cos(t),sin(t)
def target(alpha):
 m,n=w(x)
 return (p*a*c+v*b*d-t3/3+(c*(1-p*p)+d*(1-v*v)+alpha*(c*m*m+d*n*n-(p*m+v*n)*(c*p*m+d*v*n))))/4
def ratio(s,X,Y,P,V):
 xx=X-s*P; yy=Y-s*V
 l,h=grad(xx,yy)
 return exp(U(X,Y)-U(xx,yy)+.5*(P*P+V*V-(P+s*l)**2-(V+s*h)**2))
def defect(alpha,h):
 s=h/2;P=p+s*a;V=v+s*b;X=x-s*P;Y=y-s*V
 m,n=w(X)
 z=0
 for i,t in [(0,2/3),(sqrt(3),1/6),(-sqrt(3),1/6)]:
  for j,u in [(0,2/3),(sqrt(3),1/6),(-sqrt(3),1/6)]:
   A=exp(-(1+alpha)*h);B=exp(-h)
   f=A*(m*P+n*V)+sqrt(1-A*A)*i
   g=B*(-n*P+m*V)+sqrt(1-B*B)*j
   z+=t*u*ratio(s,X,Y,m*f-n*g,n*f+m*g)
 return (z-ratio(-s,X,Y,P,V))/h**3

for k in (0,1,4):
 a1=defect(k,.002)
 a2=defect(k,.001)
 check(abs(2*a2-a1-target(k))<.0002)
 print(k,round(target(k),8),round(2*a2-a1,5))
from math import sinh
def deriv(N):
 dt=20/N
 return sum((t*exp(-t))**3*exp(-1)*sinh((1+t)*exp(-t))*dt/24 for t in [(i+.5)*dt for i in range(N)])
check(deriv(4000)>0 and abs(deriv(4000)-deriv(8000))<1.e-11)
print('residual derivative',round(deriv(8000),10))
