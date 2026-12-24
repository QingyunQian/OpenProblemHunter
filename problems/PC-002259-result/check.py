def check(value):
    if not value: raise ArithmeticError("test failed")

from math import atanh,log,exp,hypot
def h(p):return -p*log(p)-(1-p)*log(1-p)
b,c,q,r=1.,2.,1.,.6
p=1/(1+exp(b));s=1/(1+exp(c))
for w in [0,.4,1.]:
    k=(q*q/(2*p*(1-p))+(.5*q)**2/(2*s*(1-s))+w*w*atanh(r)/(4*r))/(c*q)
    for M in [200,400,800,1600]:
        def F(d):
            return M*(h(p-q/M)-h(p)+h(s+d/M)-h(s)+2*(h((1+hypot(r,w/(2*M)))/2)-h((1+r)/2)))
        a,z=0.,2.
        check(F(a)<0<F(z))
        for _ in range(60):
            d=(a+z)/2
            if F(d)>0:z=d
            else:a=d
        check(abs(F(d))<1e-10 and abs(M*(d-.5)-k)<25/M)
    print(w,round(M*(d-.5),6),round(k,6))
