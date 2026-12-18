from math import exp,cos
for T in (.3,1.,3.):
    E=[0.,.4,.7,0.]
    def w(i,j):return exp(-max(0,E[j]-E[i])/T)
    p=w(1,2)/(w(1,0)+w(1,2))
    q=w(2,3)/(w(2,1)+w(2,3))
    hit=p*q/(1-p*(1-q))
    if abs(hit-p*(q+(1-q)*hit))>1e-12:raise ArithmeticError
    r=exp(-1/T)*hit
    prob=exp(-r)
    signed=0.
    for i in range(50):
        signed+=(-1)**i*prob
        prob*=r/(i+1)
    if abs(signed-exp(-2*r))>1e-13:raise ArithmeticError
    print(T,hit,r,(1-signed*cos(.1))/2)
