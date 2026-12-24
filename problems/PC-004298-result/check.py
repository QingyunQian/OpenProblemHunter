def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,sqrt,pi,exp
def data(r,n):
 g=sqrt(r)
 T=32
 h=1/n
 E=sqrt(T*T+r)
 a=sqrt((1+T/E)/2)
 b=-sqrt((1-T/E)/2)
 Y=[[],[]]
 for j in range(2*T*n+1):
    x=-T+j*h
    z=sqrt(x*x+r)
    Y[0].append(abs(b)**2)
    Y[1].append(abs(sqrt((1+x/z)/2)*a+sqrt((1-x/z)/2)*b)**2)
    w=x+h/2
    z=sqrt(w*w+r)
    c=cos(h*z/2)
    t=-1j*sin(h*z/2)/z
    a,b=c*a+t*(w*a+g*b),c*b+t*(g*a-w*b)
 return Y
def width(y,n,noise=0):
 d=y[-1]-y[0]
 if d<=24*noise:return None
 def w(q):
    a=next(j for j,x in enumerate(y) if abs(x-y[0])>.1*d+q)
    b=len(y)-1-next(j for j,x in enumerate(y[::-1]) if abs(x-y[-1])>.1*d+q)
    return max(0,b+1-(a-1))/n
 return round(d,9),w(2.2*noise),w(0),w(-2.2*noise)

for d in [.1,.5,1,2,4,8,16]:
    coarse=data(d,256)
    fine=[y[::4] for y in data(d,1024)]
    for j in [0,1]:
        check(max(abs(a-b) for a,b in zip(coarse[j],fine[j]))<.0002)
        check((width(fine[j],256,.00005) is None)==(j==1 and d>=8))
    print(d,*(width(y,256,.00005) for y in fine))
