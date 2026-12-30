from math import exp,expm1,log
from scipy.stats import binom,beta
for q in [1e-5,.1,1]:
    r=exp(-q)
    for span in (1,10,100,1000):
        m=1+round(span/q)
        u=-expm1(-q)
        print(q,m,"markov",.5*exp((m-1)*log(1-u/2)),"parity ceiling",binom.cdf(4,m-1,u),
              "circle floor",(1-r**m)/(8*m*u),"second-moment ceiling",min(.5,(1+r)/(m*u)))
# Conditional second-pass sample after first survival
for n,k in [(1000,500),(10000,5000),(10000,5100),(1000,999)]:
    p=beta.ppf(.95,k+1,n-k)
    r=2*p-1
    print(n,k,"one-sided upper on r",r,"on alpha",-1e-5/log(r))
