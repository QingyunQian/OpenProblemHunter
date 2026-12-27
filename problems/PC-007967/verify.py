from itertools import product
from math import log,exp,tanh,cosh,sqrt,atanh
for n in (2,5,10):
    for r in (-1.,-.8,0.,.75,1.):
        D=0.
        for s in product([-1,1],repeat=n):
            w=.5
            for a,b in zip(s,s[1:]):w*=.5*(1+r*a*b)
            D+=w*sum(s)**2
        rhs=n+2*sum((n-i)*r**i for i in range(1,n))
        if abs(D-rhs)>1.e-10:raise ValueError('domain covariance')
        if n==10: print(n,r,D)
e=.01
a=log((1-e)/e)
for y in (-3.,0.,2.5):
    for D in (.1,1.,10.):
        def U(s,y):
            b=sqrt(.25+2*s/D)
            return cosh(a/2)*cosh(b*y)/(cosh(y/2)*cosh(b*a))
        h=D*1e-5
        m=(U(-h,y)-U(h,y))/(2*h)
        exact=2*(a*tanh(a/2)-y*tanh(y/2))/D
        if abs(m-exact)>1e-6*exact:raise ValueError('mean')
        h=.0002
        s=.23*D
        f=lambda t:U(s,t)
        lhs=.5*D*((f(y-h)-2*f(y)+f(y+h))/h**2+tanh(y/2)*(f(y+h)-f(y-h))/(2*h))
        if abs(lhs-s*f(y))>1.e-6*D:raise ValueError('generator')
        print('y,D,mean',y,D,exact)
