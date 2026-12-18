from math import exp,log,sqrt
u=log(1201)
def f(t): return 2*exp(1.5*t)
m=100000
v=sum(f((i+.5)*u/m) for i in range(m))*u/m
w=4*(1201**1.5-1)/3
if abs(v/w-1)>1e-8: raise ArithmeticError
d=w*1e-18/6e-11
if d*3*exp(1)>=.0076: raise ArithmeticError
print("integral %.6f factor %.10f bound %.10f required %.6f"%(w,d,d*3*exp(1),.01/d))
