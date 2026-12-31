import numpy as np
from pathlib import Path
from types import ModuleType
for nx,nu,U,g in [(56,85,1000,24),(224,85,1000,24),(224,420,1000000,44)]:
    code=Path("verify_all.py").read_text().replace("0.5, 56)","0.5, %d)"%nx).replace("1e3, 85)","%d, %d)"%(U,nu))
    print(nx,nu,U,g,flush=True)
    cc=ModuleType("model")
    exec(code,cc.__dict__)
    cc._ACTIVE_GL=g
    n=320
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
