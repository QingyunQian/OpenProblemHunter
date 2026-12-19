from math import sqrt,log
D=[[int(i>j)-int(i<j) for j in range(4)] for i in range(4)]
def sq(a):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*a)] for row in a]
T=sq(D)
A=[[int(i==j)-T[i][j] for j in range(4)] for i in range(4)]
if sq(A)!=[[-8*x for x in row] for row in T]: raise ArithmeticError
r=sqrt(8/(A[0][0]*A[1][1]-A[0][1]**2))
if abs(r*r-2/3)>1e-14: raise ArithmeticError
n=(1/r-1)/2
s=(1+n)*log(1+n)-n*log(n)
def f(x):
    t=1-(1-r)*x*x
    return (1-r)*x*log((1+t)/(1-t))/(t*t)
m=30000
v=sum(f((i+.5)/m) for i in range(m))/m
if abs(v-s)>1e-8: raise ArithmeticError
print("strength %.9f entropy %.9f integral %.9f"%(r,s,v))

from math import log,log1p,sqrt
for n in (4,16,64,256):
    for k in (1,int(sqrt(n)),n):
        us=[.6/(1+(j%3)) for j in range(k)]
        Q=sum(us)
        S=0
        for u in us:
            r=sqrt(1-u)
            x=(1/r-1)/2
            S+=(1+x)*log1p(x)-x*log(x)
        h=sum(u*(1-log(u)) for u in us)
        if not Q<=h<=Q*(1+log(n/Q))+1e-12:raise ArithmeticError
        if not .1*h<=S<=2*h:raise ArithmeticError
print("12 conditioned leakage trace and rank examples verified")
