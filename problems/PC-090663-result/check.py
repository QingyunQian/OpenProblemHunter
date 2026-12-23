def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import permutations,product
from fractions import Fraction as F
from math import cos,pi,exp,tanh,log
for l in range(1,8):
    seen=0
    for p in permutations(range(l)):
        j=0;cyc=[]
        while j not in cyc:cyc.append(j);j=p[j]
        if len(cyc)==l:seen+=1
    from math import factorial
    check(seen==factorial(l-1))
    weight=0
    for x in product((0,1),repeat=l):
        y=x[1:]+x[:1]
        a=1
        for u,v in zip(x,y):a*=F(1+int(u!=v),4)
        weight+=a
        for cut in range(l+1):
            b=sum(i-j for i,j in zip(x[:cut],y[:cut]))
            if b:check(0<cut<l and abs(b)<=l)
    check(weight==F(3,4)**l+F(-1,4)**l)
def K(beta):
    n=8192
    def term(x):return tanh(beta*x/2)/x if abs(x)>1e-12 else beta/2
    return sum(term(2*cos(2*pi*i/n)) for i in range(n))/n
check(abs((K(128)-K(64))/log(2)-1/pi)<.001)
print('cycle counts, spin norm sums and logarithmic kernel increment passed')
