from itertools import product
from cmath import exp,pi
def B(x):return [4*a+x[i-1]+x[(i+1)%len(x)] for i,a in enumerate(x)]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(x,y):return [a+b for a,b in zip(x,y)]
for L in range(3,32):
    for n in (3,5,9,15,101,100003):
        r=[1]+[0]*(L-1);s=[0]*L;u=1
        while 2*19**u<n:u+=1
        seen=set()
        for t in range(max((L+1)//2,u)):
            for sign in (-1,1):
                l=tuple(sign*j%n for j in r+s)
                if l in seen:raise ArithmeticError
                seen.add(l)
            s=add(s,add(r,r));r=add(r,B(s))
n=3;D=list(product(range(n),repeat=3));w=2j*pi/n
r=[1,0,0];s=[0,1,-1];b=add(s,add(r,r));a=add(r,B(b))
def U(x,y):
    return exp(w*dot(y,B(y))/2)*sum(exp(w*(dot(k,x)-dot(k,y)-dot(k,k))) for k in D)/len(D)
err=0
for x in D:
    for y in D:
        lhs=exp(w*(dot(x,r)+dot(s,r)/2))*U(add(x,s),y)
        rhs=exp(w*(dot(a,y)-dot(a,b)/2))*U(x,add(y,[-i for i in b]))
        err=max(err,abs(lhs-rhs))
if err>1e-12:raise ArithmeticError
print("modular windows passed; full WU=UW' max error",err)
