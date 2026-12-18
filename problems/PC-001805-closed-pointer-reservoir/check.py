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
