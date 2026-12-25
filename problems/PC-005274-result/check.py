def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,log,erf,pi,sqrt
def simulate(f,k0=2.8,A0=.0001,scale=392,kp=2.2,ap=1.45,dt=.0001):
 k=min(130,k0*f**kp)
 A=A0*f**ap/.6
 tau=.12+2.36*f**1.5/(12+f**1.5)
 X0=.6*5700*f
 def X(t):
  e=exp(-(k*t)**2)
  return X0*e/(1+A*X0/k*(sqrt(pi)/2*erf(k*t)))
 def rate(t):return A*X(t)**2/(1.2*scale)
 b=0
 out=[1-1.13*f**.55/(3.5+f**.55)]
 for j in range(1,round(.9/dt)+1):
  t=j*dt
  h=rate(t-dt/2)
  c=h+1/tau
  b=h/c+(b-h/c)*exp(-dt*c)
  out.append((1-1.13*(f*exp(-t/.0033))**.55/(3.5+(f*exp(-t/.0033))**.55))*(1-.55*b))
 return out
def sample(out,dt=.0001):
 i=min(range(round(.04/dt),len(out)),key=out.__getitem__)
 print('min',round(dt*i,4),*[round(out[round(t/dt)],4) for t in (0,.04,.1,.25,.45,.65,.85)])
for f in [1,4.5,10]:sample(simulate(f))
for f in [1,4.5,10]:
 v=simulate(f);j=min(range(400,len(v)),key=v.__getitem__)
 print(f,j/1e4,round((.85-j/1e4)/log((1-v[j])/(1-v[8500])),4),round(v[j],6))
 fine=simulate(f,dt=.00005)
 check(max(abs(x-y) for x,y in zip(v,fine[::2]))<.00015)
 if f==1:check(.20<j/10000<.23 and .80<v[j]<.82 and v[400]>.9)
 else:check(all(y>x for x,y in zip(v[400:],v[401:])))
 for y in v[::100]:
  for z in (0.,.1,.35):
   tr=1/(.09-1j*z+(y/2)**2/(.12-1j*z))
   check(abs(4*(1/tr-.09+1j*z)*(.12-1j*z)-y*y)<1e-11)
w=simulate(4.5,kp=0,ap=0)
check(.09<w.index(min(w[400:]))/10000<.10)

from math import pi,sqrt
for fluence in (4.5,10):
    rate=min(130,2.8*fluence**2.2)
    speed=1000*sqrt(20/pi)*rate
    auger=1.e-4*fluence**1.45/.6
    check(speed>1.8e5 and speed<3.3e5)
    print("fluence ratio %.2f k %.4f illustrative speed %.1f A %.7f"%(fluence,rate,speed,auger))
