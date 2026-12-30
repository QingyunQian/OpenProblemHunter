import verify_all as cc
import numpy as np
cc._ACTIVE_GL=24
for n in (20,40,80,160,320,640,1280):
    s=cc.CoupledCCF_DSE(n_chi=n,chi_min=.01,chi_max=1e14)
    z=np.zeros(n,dtype=complex)
    P,Q=s.compute_Pi(z)
    U=s.compute_M(z,P,Q,scheme="uncoupled_electron")[0]
    l=np.log(s.chi_grid)
    def root(x):
        j=np.where((x.real<0)&(s.chi_grid>1e5))[0][0]
        assert x.real[j-1]>=0
        return np.exp(l[j-1]+(l[j]-l[j-1])*x.real[j-1]/(x.real[j-1]-x.real[j]))
    x=U.copy()
    for j in range(60):
        p,q=s.compute_Pi(x)
        y=s.compute_M(x,p,q,scheme='complex_pole')[0]
        res=max(abs(y-x)/np.maximum(abs(x),1e-12))
        x=y if n<1280 else .5*(x+y)
        if res<1e-8:break
    p,q=s.compute_Pi(x)
    c=root(x)
    print('n',n,'unc',root(U),'coupled',c,'g',cc.ALPHA*c**(2/3),'step',res,flush=True)
    for t in [1.,1.6e3,1e5,2.6e6,1e8,1e10,1e12,1e14]:
        def at(w):return np.interp(np.log(t),l,w)
        print(n,t,*[abs(at(a)/at(b)-1)*100 for a,b in ((x,U),(p,P))])
