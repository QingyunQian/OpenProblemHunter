from math import exp,erfc,sqrt,pi,log,log1p,ceil
from scipy.integrate import quad
a=.85
mu=4*a*exp(-a*a/4)/sqrt(pi)-2*a*a*erfc(a/2)
f=lambda x:4*(2*a*x-a*a)*exp(-x*x)/sqrt(pi)
assert abs(quad(f,a/2,20)[0]-mu)<1e-10 and mu>.809
s,B,k,eta,nu,z=.001,100,.01,.96,.0001,.1
n=eta*s+nu
g=eta*k*s*(1+s)/(B+1+k*s)
h=(1-z)/(1+(n-g)*(1-z))
R=h*g*.809-(h*g)**2
L=log1p(1/n)
C=k*s/(sqrt(B+1)+sqrt(B))**2
E=R*L/(L-log(z))
print(mu,E,C,E/C)
assert E/C>2.08 and exp(-1e8*E)<.0057
for M in (1,10**7,10**8,10**9,10**10):
    K=ceil(M*E/L)
    print(M,K,exp(-E*M))
    assert min(K*L,M*R+(K-1)*log(z))>=M*E-1e-13
