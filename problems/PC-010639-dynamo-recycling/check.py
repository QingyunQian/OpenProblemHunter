from math import sqrt
k,d,l,q=1.,.2,.2,.1
def L(s,r):
    a=s-k-q*r
    b=-r-d
    return (a+b+sqrt((a-b)**2+4*(1-l)*r*k))/2
for r in [.02,.1,.4,1.,2.,4.,8.]:
    sc=k+q*r-(1-l)*k*r/(r+d)
    u=L(.8,r)
    v=(L(.8,r+1e-6)-L(.8,r-1e-6))/2e-6
    sign=(1-l)*k*(u+d)-q*(u+r+d)**2
    if abs(L(sc,r))>1e-12 or sign*v<=0 or (u>0)!=(.8>sc): raise ArithmeticError
    m=2/sc-1
    x=m/(1+k/(r+d))
    y=m-x
    if max(abs((2/(1+m)-k-q*r)*x+(1-l)*r*y),abs(k*x-(r+d)*y))>1e-12: raise ArithmeticError
    print("r %.2f threshold %.6f exponent %.6f derivative %.6f saturation %.6f"%(r,sc,u,v,m))
