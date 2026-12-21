from math import *
for b in (4,8,16,32):
 for ns in [1e-3,1e-4,1e-5]:
    k=.01;nb=100.
    g=k*ns*(1+ns)/(nb+1+k*ns);n=ns-g
    mu=sqrt(pi)/2*sin(pi/b)/(pi/b)
    C=k*ns/(sqrt(nb+1)+sqrt(nb))**2
    L=log1p(1/ns)
    best=0
    for j in range(1,1000):
        z=j/1000
        h=(1-z)/(1+n*(1-z))
        R=mu*mu*h*g*(1-2*h*g)
        f=R*L/(L-log(z))/C
        if f>best:best=f;x=z
    print(b,ns,best,x)
