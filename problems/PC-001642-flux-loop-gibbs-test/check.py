from math import log,sqrt
for c in (.01,.2,.7,.95):
    v=[1+c,1-c]
    w=[1-1/x for x in v]
    e=sum(x*a*a for a,x in zip(w,v))
    kl=sum(x-1-log(x) for x in v)/2
    if kl>e/2+1e-12 or abs(sum(a*x for a,x in zip(w,v)))>1e-12:raise ArithmeticError
    if any(abs(x-1)>sqrt(x*e)+1e-12 for x in v):raise ArithmeticError
    print("opposite works",c,-c,"KL",kl,"bound",e/2)

# The old sign gives a false zero for drift -3x and score -3x.
v=1/3;D=1.5;D0=1
old=-3-(D-D0)*(-3)+D
new=-3+(D-D0)*(-3)+D
kl=(v-1-log(v))/2
if old!=0 or new!=-3 or not 0<kl<=new*new*v/(2*D*D):raise ArithmeticError
print("OU: old residual, new residual coefficient, KL, corrected cap",old,new,kl,new*new*v/(2*D*D))
for gamma in (1,.1,.0001):
    for ratio in (1,4,16):
        nu=2.; w=1/(1+ratio**2); z=w*w/(nu+gamma)
        totals=0
        for tf in (.5,1.5):
            j=z*(tf-1)/(1+z*(1/gamma+1/nu))
            x=1+j/gamma;y=tf-j/nu
            if abs(w*(y-x)-(gamma+nu)*j/w)>1.e-11:raise ArithmeticError
            if (x-1-log(x))/2>w*w*(gamma+nu*tf)/(2*gamma**2*nu):raise ArithmeticError
            totals+=j
        if abs(totals)>1e-12:raise ArithmeticError
print("18 bath covariances and nine cancellations verified")
