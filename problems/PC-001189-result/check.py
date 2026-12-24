def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi,tanh,atanh,hypot,tan
v=.3
for t in [0,.2,.5,.7]:
    E=hypot(v,t)
    print(t,round(2*atanh(v*tanh(E/2)/E),8))
for n in [2,8,16,32]:
    L=2*n
    k=[j*pi/(L+1) for j in range(1,L+1)]
    W=[[sum(2/(L+1)*sin(x*i)*sin(x*j)*tanh(cos(x)/2) for x in k) for i in range(1,n+1)] for j in range(1,n+1)]
    for i,row in enumerate(W):
        check(sum(abs(w)*1.25**abs(i-j) for j,w in enumerate(row))<tan(.625))
    check(abs(W[-1][-2]-.5)<.5)
print("weighted correlation bounds at four system sizes")
