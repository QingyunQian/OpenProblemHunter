from math import exp,expm1
def peak(n):
    x=n*.01
    return .1*exp(-x)-.5*expm1(-x)/x if x else .6
def W(n,clear=False):
    r=(n/1000)**(1/3)
    t=(.4 if clear else 1)*r
    return (1 if clear else min(1,r*r))*(80*(-expm1(-t))-40*t/(2+t))
lo,hi=0,1000
for _ in range(52):
    m=(lo+hi)/2
    if peak(m)>=.4: lo=m
    else: hi=m
print("threshold per litre %.9f"%m)
def change(n,p,q):
    return p*(W(n+1000*(peak(n)>=.4))-W(1000))+q*W(n,True)
for n in [20,100,200,600,1000,1500]:
    print(n,"cloud-rich %.6f clear-rich %.6f"%(change(n,.5,.1),change(n,.05,.9)))
if not (change(200,.5,.1)<0<change(200,.05,.9) and change(1500,.5,.1)>0 and change(20,.5,.1)>0): raise ArithmeticError
