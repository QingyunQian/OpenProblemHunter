from math import log,sqrt
for c in (.01,.2,.7,.95):
    v=[1+c,1-c]
    w=[1-1/x for x in v]
    e=sum(x*a*a for a,x in zip(w,v))
    kl=sum(x-1-log(x) for x in v)/2
    if kl>e/2+1e-12 or abs(sum(a*x for a,x in zip(w,v)))>1e-12:raise ArithmeticError
    if any(abs(x-1)>sqrt(x*e)+1e-12 for x in v):raise ArithmeticError
    print("opposite works",c,-c,"KL",kl,"bound",e/2)
