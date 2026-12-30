import numpy as np
from scipy.integrate import quad
for x in (.1,1.,2.):
    # alpha=1/2, X=1/(4u^2), u half-normal with density 2/sqrt(pi)*exp(-u^2)
    y=quad(lambda u: 2*np.exp(-u*u-x/(4*u*u))/np.sqrt(np.pi),0,np.inf)[0]
    assert abs(y-np.exp(-np.sqrt(x)))<1e-10
    print(x,y)
for a in [.25,.5,.9,1.]:
    print('relative dilation at p=1, scale 3',a,3**(a-1))
for b in [0.,1.,3.]:
    for t in (2.,6.,9.):
        def f(t):return .7*t-1.5*np.log(t)-b*b/(4*t)
        d=(f(t+1e-5)-f(t-1e-5))/2e-5
        assert abs(d-(.7-1.5/t+b*b/(4*t*t)))<1e-8
        print('b log_s effective slope',b,t,d)
