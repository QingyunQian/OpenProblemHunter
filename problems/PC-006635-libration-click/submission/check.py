from math import comb,sqrt
q,r,e,d,l=.5,.15,.8,.0001,.9
t=1-r
G=lambda x:sqrt((1-q*q)/(1-q*q*x*x))
g=lambda x:G(x)*q*q*x/(1-q*q*x*x)
P=1-(1-d)*G(1-r*e)
F=t*(g(r)-(1-d)*g(r*(1-e)))/P
x=1-2*l
W=(G(t*x+r)-(1-d)*G(t*x+r*(1-e)))/P
A=B=C=M=0.
for i in range(32):
    n=2*i
    p=sqrt(1-q*q)*comb(n,i)*(q/2)**n
    M+=p
    for j in range(n+1):
        w=p*comb(n,j)*r**j*t**(n-j)*(1-(1-d)*(1-e)**j)
        A+=w
        B+=w*(n-j==1)
        C+=w*x**(n-j)
print(P,F,W,1-M)
assert max(abs(P-A),abs(F-B/A),abs(W-C/A))<1e-11 and W<-.49
