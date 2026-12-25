def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp
def mean(a,n):
 # a=u/gamma and rescale y=x/a
 ys=[30*(i+.5)/n/a for i in range(n)]
 w=[y*(1+y*y)**2*exp(y*y-2*a*(y+y**3/3)) for y in ys]
 return sum(v/(1+y*y) for v,y in zip(w,ys))/sum(w)
for a in (.5,1,2,5,10,30,100):
 m=mean(a,50000)
 print(a,round(m,8),round((1-m)*a*a,7))
 check(0<m<a*a/(1+a*a))
 check(abs(m-mean(a,100000))<1.e-6)
check(abs((1-m)*a*a-1.5)<.001)
