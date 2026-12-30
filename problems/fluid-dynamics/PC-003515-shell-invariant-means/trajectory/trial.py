import numpy as np
def means(lam,eps,k,N):
    a=lam**(2/3)
    c=eps**2/2*(1+1/a)
    target=(np.sqrt(c*c+4/a)-c)/2
    r=0.
    for n in range(N,0,-1):
        r=1/(a*(r+c+k*a**(2*n)))
    return r,target
for eps in [.1,.4,1.]:
    for h in [6,7,20,21,80,81]:
        r,y=means(2,eps,2**(-4*h/3),h+40)
        print(eps,h,r,y,r-y)
