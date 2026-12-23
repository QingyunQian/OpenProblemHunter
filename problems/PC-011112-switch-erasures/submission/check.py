import numpy as np
I=np.eye(2)
Z=np.diag([1.,-1.])
X=I[::-1]
e=.92
b=1-e
for p,x in [(.5,0),(2/3,.03)]:
    m=2*p-1
    r=2*np.sqrt(p*(1-p)*(1-x*x))
    a=1+x+2*b*m/e
    c=1-x
    B=[Z,x*Z+np.sqrt(1-x*x)*X]
    C=[(a*Z+r*X)/np.hypot(a,r),(c*Z-r*X)/np.hypot(c,r)]
    w=np.sqrt([p,0,0,1-p])
    S=sum((-1)**(i*j)*w@np.kron(b*I+e*B[i],b*I+e*C[j])@w for i in (0,1) for j in (0,1))
    assert abs(S-2*b*b-2*e*b*m-e*e*(np.hypot(a,r)+np.hypot(c,r)))<1e-12
    f=1+e*(e+b*p)/2+S/8
    print(p,f)
    assert (f<1.743 if p==.5 else f>1.7508)
