def check(value):
    if not value: raise ArithmeticError("test failed")

def response(a,b,r=.12,m=24):
 D=lambda n:r+1j*n
 v=lambda n:-a*D(n)/(2*(D(n)**2+b*b))
 row={}
 for n in range(-m,m+1,2):
  l=-a*v(n-1)/2
  u=-a*v(n+1)/2
  d=D(n)+l+u
  f=-r if n==0 else 0
  if n>-m:
   w,g=row[n-2]
   d-=l*w
   f-=l*g
  row[n]=(u/d,f/d)
 z={m+2:0,-m-2:0}
 for n in range(m,-m-1,-2):
  w,g=row[n]
  z[n]=g-w*z[n+2]
 y={n:v(n)*(z[n-1]+z[n+1]) for n in range(-m-1,m+2,2)}
 x={n:-b*t/D(n) for n,t in y.items()}
 tail=a*abs(y[m+1])/r
 return x,tail
for g in (1.3,15):
 x,t=response(.9,g)
 print(g,t,[(n,x[n],n**4*abs(x[n]/x[1])**2) for n in [1,3,5]])
for b in (1.3,15):
 x,t=response(.9,b)
 y,u=response(.9,b,m=36)
 check(max(abs(x[n]-y[n]) for n in range(1,7,2))<1e-12 and t<1e-20)
 check(all(abs(x[n].conjugate()-x[-n])<1e-13 for n in (1,3,5)))
x,_=response(.9,1.3)
y,_=response(.9,15)
for n,bound in ((3,.04),(5,.01)):
 check(10*abs(y[n])<bound*abs(x[n]))
 print('background ratio',n,round(10*abs(y[n]/x[n]),8))
