from math import exp,sqrt,isclose
for K in (2,31,1000):
    p=(1-exp(-.5))/2
    energy={}
    for n in range(1,K+1):
        for j,prob in enumerate((1-p,p)):
            energy[j,n-j]=prob/K
    matter=sum(j*w for (j,n),w in energy.items())
    ladder=sum(n*w for (j,n),w in energy.items())
    if not isclose(matter,p) or not isclose(ladder+matter,(K+1)/2):raise ArithmeticError
    if not isclose(sqrt(2-2*(K-1)/K),sqrt(2/K)):raise ArithmeticError
    print(K,round(matter,9),round((K+1)/2-ladder,9))

from math import sin,cos,pi,sqrt
for K in (4,8,32,128):
    beta=[sqrt(2/(K+1))*sin(pi*j/(K+1)) for j in range(1,K+1)]
    if abs(sum(x*x for x in beta)-1)>1e-13:raise ArithmeticError
    for j in range(1,min(K,6)+1):
        ov=sum(a*b for a,b in zip(beta,beta[j:]))
        if j==1 and abs(ov-cos(pi/(K+1)))>1e-13:raise ArithmeticError
        if 2-2*ov>(pi*j/(K+1))**2+1e-13:raise ArithmeticError
    print("sine battery K, unit-shift overlap",K,sum(x*y for x,y in zip(beta,beta[1:])))
