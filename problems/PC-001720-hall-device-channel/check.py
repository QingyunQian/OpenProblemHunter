from math import exp,cos
for T in (.3,1.,3.):
    E=[0.,.4,.7,0.]
    def w(i,j):return exp(-max(0,E[j]-E[i])/T)
    p=w(1,2)/(w(1,0)+w(1,2))
    q=w(2,3)/(w(2,1)+w(2,3))
    hit=p*q/(1-p*(1-q))
    if abs(hit-p*(q+(1-q)*hit))>1e-12:raise ArithmeticError
    r=exp(-1/T)*hit
    prob=exp(-r)
    signed=0.
    for i in range(50):
        signed+=(-1)**i*prob
        prob*=r/(i+1)
    if abs(signed-exp(-2*r))>1e-13:raise ArithmeticError
    print(T,hit,r,(1-signed*cos(.1))/2)

from math import pi
total=active=0.
for s,t in ((1,1),(1,-1),(-1,1)):
    energy=[0.,.24+.02*s,.24+.02*t,0.]
    def rate(i,j):
        return 1e9*exp(-2*50*abs(i-j)/80-max(0.,energy[j]-energy[i])/.020)
    a=sum(rate(1,k) for k in (0,2,3))
    d=sum(rate(2,k) for k in (0,1,3))
    b,c=rate(1,2),rate(2,1)
    def solve(x,y):
        det=a*d-b*c
        u,v=(d*x+b*y)/det,(c*x+a*y)/det
        if max(abs(a*u-b*v-x),abs(d*v-c*u-y))>1e-12*(1+abs(x)+abs(y)):raise ArithmeticError
        return u,v
    p=solve(rate(1,3),rate(2,3))
    dwell=solve(1.,1.)
    def launch(z): return sum(rate(0,i)*z[i-1] for i in [1,2])
    total+=launch(p)
    active+=launch(dwell)
    if not 0<min(p)<=max(p)<1 or min(dwell)<=0:raise ArithmeticError
    print("path",s,t,"odd/s %.7g occupancy %.7g"%(launch(p),launch(dwell)))
omega=2*pi*1e6**2/2e9
err=(1-exp(-2*total*1e-6)*cos(omega*1e-6))/2
if not (0<err<1 and 0<active<.001): raise ArithmeticError
print("contrast/s %.8g occupancy %.8g error/braid %.8g"%(2*total,active,err))
