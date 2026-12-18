from itertools import product
from math import exp,isclose
n=4
def flip(a,i):return a[:i]+(-a[i],)+a[i+1:]
def mul(a,b):return tuple(x*y for x,y in zip(a,b))
def energy(s,t):
    return -sum((2+3*t[i]*t[i-1])*s[i]*s[i-1]+t[i] for i in range(n))
def ladder(s,m):
    return -sum(2*s[i]*s[i-1]+3*m[i]*m[i-1]+s[i]*m[i] for i in range(n))
def w(d):return 1/(1+exp(d))
count=0
for z in product((-1,1),repeat=2*n):
    s,t=z[:n],z[n:]
    m=mul(s,t)
    if ladder(s,m)!=energy(s,t):raise ArithmeticError
    for i in range(n):
        for v in (False,True):
            a=flip(s,i) if v else s
            b=m if v else flip(m,i)
            d=energy(a,flip(t,i))-energy(s,t)
            if d!=ladder(a,b)-ladder(s,m) or not isclose(w(d),exp(-d)*w(-d)):raise ArithmeticError
            count+=1
print("checked transitions",count)
