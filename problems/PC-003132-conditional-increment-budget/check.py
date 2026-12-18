from math import exp,pi,sqrt
def check(p,R):
    v=1-p+p*R
    m=[0]*4
    b=[0]*4
    for j in range(50000):
        y=(j+.5)*.0004
        for w,s in [(1-p,1/v),(p,R/v)]:
            f=.0008*w*exp(-y*y/(2*s))/sqrt(2*pi*s)
            for i in range(4):
                m[i]+=f*y**(2*i)
                b[i]+=f*y**(2*i)/s
    h=15*(1-p+p*R**3)/v**3
    k4=b[2]/m[2]
    k6=b[3]/m[3]
    if max(abs(h-m[3]),abs(h*k4*k6-15),abs(m[1]-1))>1e-8: raise ArithmeticError
    print("p %.4f R %.3f k4 %.7f k6 %.7f H6 %.7f"%(p,R,k4,k6,h))
for p in [0,.05,.2,.5,1]: check(p,2)
for x in [.1,.01,.001]:
    R=x**(-.4)
    p=x**.65
    v=1-p+p*R
    print("scale",x,"variance %.7f H6 %.7f"%(v,15*(1-p+p*R**3)/v**3))
