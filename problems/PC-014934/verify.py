"""Two endpoint test for a common translational shift, energies in meV."""
from math import asinh,sinh
W=20.
x,y=2.9,5.8
X,Y=3.7,7.
r,R=y/x,Y/X
def L(d,h):
    return (asinh(W/d)+asinh(min(W,h)/d))/2
def edge(d,D,h):
    return D*sinh(asinh(h/d)+asinh(W/d)-asinh(W/D))
print("cutoff, ratios",W,r,R)
for z in [1.5,5.,10.,15.]:
    print(z,"required outer final edge",round(edge(x,X,z),5))
for e,f,s in [(1.5,16.,5.),(30.,1.,9.)]:
    a,b=L(x,e),L(y,f)
    A,B=L(X,e+s),L(Y,f+s)
    c=(A-a)/(R-r)
    N=c*(1/R-1/r)/(B-b)
    d,h=a-c*r,N*b-c/r
    det=d*h-c*c
    v,w,t=h/det,-c/det,d/det
    print("edges shift",e,f,s,"N2/N1, V11,V12,V22, det(inverse)")
    print(*(f"{j:.7f}" for j in [N,v,w,t,det]))
    if N<=0 or w<=0: raise ArithmeticError
    for m,n,l,u in [(x,y,a,b),(X,Y,A,B)]:
        err=max(abs(m-v*l*m-w*N*u*n),abs(n-w*l*m-t*N*u*n))
        other=(v*t-w*w)*l*N*u
        print("other eigenvalue",round(other,6))
        if err>1.e-10 or other>=1: raise ArithmeticError
