from math import exp,expm1
def M(T,d): return .8+(d-.8)*exp(-T)-.36*expm1(-T)/T
def root(d,target):
    a,b=.00001,20
    for _ in range(48):
        t=(a+b)/2
        if M(t,d)>target: a=t
        else: b=t
    if abs(M(t,d)-target)>1e-10: raise ArithmeticError
    return t
def run(T,d):
    u=0
    for time,r in [(T,.36/T),(40,0)]:
        h=time/40000
        for _ in range(40000):
            k=1 if d+u<1 else .2
            d+=h*(.8-k*d)
            u+=h*(r-u)
    return d
for d in [.82,.9,.95]:
    t=root(d,1)
    if run(.8*t,d)<3.9 or run(1.2*t,d)>.81: raise ArithmeticError
    print("initial %.2f rates for margins -0.01,0,+0.01"%d,*(("%.8f"%(.36/root(d,w))) for w in (.99,1,1.01)))

from math import exp,expm1
def overshoot(T):
    C=.72
    lag=C*expm1(-.2)/.2
    if not .8-.2>(1-.2)*C:raise ArithmeticError
    return .8+lag*exp(-T)-C*expm1(-T)/T
peaks=[overshoot(t) for t in (.001,2.,8.)]
if not (peaks[0]<.87 and peaks[1]>1.02 and peaks[2]<.90):raise ArithmeticError
print("rise leg and return peaks",peaks)
