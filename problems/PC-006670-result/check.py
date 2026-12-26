def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt,exp,sinh,cosh,cos,sin,pi
import cmath
def widths(t,M=60000):
 # a=m=c=1, beta=4, variance 1 spatial probe
 U=2+0j
 B=2.
 for j in range(M):
  h=(j+.5)*pi/(2*M)
  w=2*sin(h)
  x=w*t
  f=cos(h)**2/(w*M)
  s=sinh(2*w)
  U+=f*complex(cosh(2*w)*2*sin(x/2)**2/s,sin(x))
  B+=f*2*(sinh(w)**2+sin(x/2)**2)/s
 return U,B
def ratio(u,t,U,B):
 return (cmath.sqrt(B/U)*cmath.exp(.5*(t*u)**2*(1/B-1/U))).real
for t in (20,80,320,1280):
 U,B=widths(t)
 print(t,round(U.real-t/4,6),round(U.imag,6),round(B-t/4,6))
 for v in (.4,sqrt(pi/8),.9):
  print(round(v,4),round(ratio(v,t,U,B),7),round(cos(4*v*v),7))
check(abs(U.imag-.5)<1.e-5 and abs(U.real-B)<1.e-5)
c=B-t/4
check(abs(t*ratio(sqrt(pi/8),t,U,B)-(1+4*pi*c))<.55)
for u in (.4,.9):
 check(abs(ratio(u,t,U,B)-cos(4*u*u))<.012)
print('node test',round(t*ratio(sqrt(pi/8),t,U,B),5),round(1+4*pi*c,5))

from math import cos,sqrt,pi
for j in range(7):
    uj=sqrt((2*j+1)*pi/8)
    check((uj>1)==(j>0))
    check(abs(cos(4*uj*uj))<1.e-13)
    check(abs(1.e5*cos(4*uj*uj-1.e-5)-(-1)**j)<1.e-8)
print('interior and exterior front-node signs checked')


# Use the full complex width, rather than a shifted test cosine.
for t in (2560,10240):
    U,V=widths(t,120000)
    for j in range(3):
        uj=sqrt((2*j+1)*pi/8)
        D=1+4*pi*c*(2*j+1)
        x=sqrt(((2*j+1)*pi+cmath.phase(U))*abs(U)**2/U.imag)
        check(abs(ratio(x/t,t,U,V))<1e-10)
        y=(-1)**j*t*ratio(uj,t,U,V)
        check(abs(y/D-1)<.06)
        check(abs((x-t*uj)-D/(8*uj))<.08)
        print("time %d node %d coefficient %.6f target %.6f offset %.6f"%(t,j,(-1)**j*y,(-1)**j*D,x-t*uj))
