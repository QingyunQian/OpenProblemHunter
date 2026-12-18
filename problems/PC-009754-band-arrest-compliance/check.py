from math import sqrt
for H in (20,50,100):
    k=50/H
    a=.1/(k-1) if k>1 and .1<=k-1 else 1.1/k
    if abs(2.1-k*a-(2-min(1,a)))>1e-12:raise ArithmeticError
    D=[a/2,(a+2.1*a-k*a*a/2)/2]
    if [d>1 for d in D] != [H==100,H>=50]:raise ArithmeticError
    m=100
    v=sum(1+2.1-k*a*(j+.5)/m for j in range(m))*a/(2*m)
    if abs(v-D[1])>1e-10:raise ArithmeticError
    print("length, stiffness, arrest slip, damage without rupture",H,k,a,D)
