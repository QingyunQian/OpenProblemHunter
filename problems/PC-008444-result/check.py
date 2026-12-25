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

from math import sqrt,cos,pi
print("background ratio 1",round(10*abs(y[1]/x[1]),8))
for j in (2,4):
 f,_=response(.9*sqrt(6/(j*(j+1))),1.3)
 print("fixed central vertex",j,[(n,n**4*abs(f[n]/f[1])**2) for n in (3,5)])
# Direct covariance propagation. Entries stored row-major.
def direct(j,shape,steps):
    a,b,r=.9,1.3,.12
    n=2*j+1
    h=2*pi/steps
    d=[sqrt(j*(j+1)-m*(m+1))/2 if shape=='spin' else sqrt(6)/2 for m in range(-j,j)]+[0]
    f0=[float(p==q)*(.5 if p==j else float(p<j)) for p in range(n) for q in range(n)]
    f=f0[:]
    mat=[(-r-1j*b*(p-q)) for p in range(n) for q in range(n)]
    adj=[]
    for p in range(n):
        for q in range(n):
            u=n*p+q
            adj.append(((u-n)%(n*n),(u+n)%(n*n),(u-1)%(n*n),(u+1)%(n*n),d[p-1],d[p],d[q-1],d[q]))
    def rhs(F,t):
        g=-1j*a*cos(t)
        return [mat[k]*F[k]+r*f0[k]+g*(l*F[L]+u*F[U]-v*F[V]-w*F[W]) for k,(L,U,V,W,l,u,v,w) in enumerate(adj)]
    def adv(F,k,s):
        return [v+s*ds for v,ds in zip(F,k)]
    amp=[0j]*6
    for i in range(37*steps):
        t=(i%steps)*h
        if i>=36*steps:
            A=sum(d[p]*(f[p*n+p+1]+f[(p+1)*n+p]) for p in range(n-1))
            for z in (1,3,5):
                amp[z]+=A*complex(cos(z*t),-cos(pi/2-z*t))/steps
        k1=rhs(f,t)
        k2=rhs(adv(f,k1,h/2),t+h/2)
        k3=rhs(adv(f,k2,h/2),t+h/2)
        k4=rhs(adv(f,k3,h),t+h)
        f=[v+h*(k+2*l+2*m+o)/6 for v,k,l,m,o in zip(f,k1,k2,k3,k4)]
    rat=[z**4*abs(amp[z]/amp[1])**2 for z in (3,5)]
    if shape=='spin':
        for z in (1,3,5):check(abs(amp[z]/(j*(j+1)/2)-x[z])<3e-7)
    print(shape,j,steps,' '.join('%.10g'%v for v in rat))
    return rat
for j,kind in [(4,'spin'),(2,'flat'),(4,'flat')]:
    u=direct(j,kind,256)
    v=direct(j,kind,512)
    check(max(abs(s/t-1) for s,t in zip(u,v))<.0005)
