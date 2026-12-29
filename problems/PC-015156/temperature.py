from math import exp,tanh
def vals(T):
    r=(.5+.4*tanh((T-65.51)/6))*(1-tanh((T-147.23)/4/.8-.11157177565710488))/2
    invK=exp(-((T-65)/2)**2)
    base=2800*exp(.018*(75-T)-.046*max(45-T,0))
    tn=base*exp(-.1*max(1-T/66,0)-3.6*r*invK)
    return tn,tn*exp(.07*r-.035),r
def quant(T,w):
    a,b,_=vals(T)
    def G(z):return .5*(exp(-z**1.35)+exp(-(10*z)**1.35))
    lo,hi=0,1e6
    for _ in range(80):
        m=(lo+hi)/2
        if (1-w)*G(m/a)+w*G(m/b)>.25:lo=m
        else:hi=m
    return hi
for T in (160,148,147,115,90,75,70,66,65,60,55,45,35,25,15,5):
    print(T,*(round(x,5) for x in (*vals(T),quant(T,.15),quant(T,.85))))
for i in range(2):
    f=lambda t:vals(t)[i]
    assert f(65)*3<min(f(75),f(55))
    assert f(115)<f(90)<f(75)<f(70)
    assert f(5)<f(25)<f(45)
for w in [.15,.5,.85]:
    assert 3*quant(65,w)<min(quant(75,w),quant(55,w))
for l,h in [(65.50,65.52),(147.21,147.25)]:
    assert (vals(l)[2]-.5)*(vals(h)[2]-.5)<0
print("Two sorting brackets and time-scale inequalities passed.")
