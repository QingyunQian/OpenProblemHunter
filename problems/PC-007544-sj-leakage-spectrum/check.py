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
