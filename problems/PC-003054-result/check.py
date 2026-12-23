def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp, log, e
def tau(beta,sample):
    a,b=-100.,100.
    for i in range(100):
        m=(a+b)/2
        if sum(p*exp(-exp(m+v-beta*x)) for p,x,v in sample)>1/e:a=m
        else:b=m
    return (a+b)/2
for k in range(1,31):
    data=[(.3,2,k/20),(.5,4+k/10,-.8),(.2,8,0.)]
    t=tau(1,data)
    y=[exp(t+v-x) for p,x,v in data]
    q=[p*exp(1-z) for (p,x,v),z in zip(data,y)]
    a=sum(s*z for s,z in zip(q,y))
    w=[s*z/a for s,z in zip(q,y)]
    deriv=(tau(1.00001,data)-tau(.99999,data))/.00002
    actual=sum(p*x for p,(_,x,_) in zip(w,data))
    check(abs(deriv-actual)<1e-7)
    z=t-actual+sum(p*v for p,(_,_,v) in zip(w,data))
    check(abs(z-log(a)-sum(p*log(p/s) for p,s in zip(w,q) if p>0))<1e-11)
    check(log(a)-1e-12<=z and (exp(exp(z))-1)/exp(z)<=(e-1)/a+1e-10)
print('30 heterogeneous mixtures passed derivative, entropy and endpoint checks')
