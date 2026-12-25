def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,expm1,sin,pi,cos
for T in (80,300,600):
 n=lambda w:1/expm1(1.438776877*w/T)
 m=(n(1983-18.5)+n(1983+18.5))/2
 D=m-n(1983)
 check(D>0)
 if T==300:check(2.8e-7<D<3.1e-7)
 print(T,'thermal',format(D,'.7g'))
c=.0299792458
for split in (0,18.5,37,74):
 for t in (.2,.45,.90):
  x=pi*c*split*t
  v=exp(-2*pi*c*8*t)*sin(x)**2
  check(abs(v-exp(-2*pi*c*8*t)*(1-cos(2*x))/2)<1e-12)
  if split==37 and t==.45:check(.507<v<.508)
  if split==37 and t==.9:check(v<1e-5)
  print(split,t,round(v,7))

from math import sqrt,atan2
def full(T,se):
    g=18.5/1983
    b=1+4*se*g*g
    # Rows correspond to the two normal modes (upper, lower).
    phi=.5*atan2(4*g,1-b)
    rot=[(cos(phi),sin(phi)),(-sin(phi),cos(phi))]
    om=[sqrt((1+b+s*sqrt((1-b)**2+16*g*g))/2) for s in [1,-1]]
    check(abs(sum(r[0]*r[1]*w*w for r,w in zip(rot,om))-2*g)<1.e-12)
    def thermal(w):return .5+(1/expm1(1.438776877*1983*w/T) if T else 0)
    def change(p):
        old=lambda i,j:sum(r[i]*r[j]*thermal(w)*w**p for r,w in zip(rot,om))
        return -old(0,1),thermal(1)-old(1,1)
    X=change(-1)
    P=change(1)
    def shift(t):
        value=0.
        for (off,diag),f in [(X,lambda w:cos(w*t)),(P,lambda w:sin(w*t)/w)]:
            u,v=[sum(r[i]*r[1]*f(w) for r,w in zip(rot,om)) for i in [0,1]]
            value+=2*u*v*off+v*v*diag
        return 2*value
    check(abs(shift(0)-2*X[1])<1.e-12)
    vals=[shift(2*pi*c*1983*i/10000) for i in range(10001)]
    print('bilinear T',T,'self-energy',se,'initial %.9g min %.9g max %.9g'%(vals[0],min(vals),max(vals)))
    check(vals[0]*(-1 if not se else 1)>0 and max(map(abs,vals))>.008)
for T in (0,300):
    for se in (0,1):full(T,se)

check(abs(2*(.5-.25*((1+37/1983)**(-.5)+(1-37/1983)**(-.5)))+.000130586882)<1.e-10)
print("zero-temperature position covariance independently checked")
