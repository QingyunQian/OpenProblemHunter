import verify_all as v, numpy as np
from scipy.special import zeta
import inspect
# Keep the archived mixed basis and increase the dimension of each block.
src=inspect.getsource(v._worker_ell_sweep)
assert src.count("= build_mixed_svd_system(")==1
exec(src.replace("    lam, Q_D", "    N=int(np.ceil(N*mult))\n    lam, Q_D"),v.__dict__)
for T in [.3,1.,1.2]:
 lm=np.array([.032,.016,.008,.004])*(1.5 if T==1.2 else 1.)
 _,echo,bd,sj,_=v.analytical_wedge_integrals(T)
 th=3*zeta(3)/(8*np.pi**3)+np.array([sj+echo,bd])
 print("T, predicted SJ, BD",T,th,flush=True)
 for v.mult in (1,1.35,1.7):
    sums=np.zeros((4,3))
    for e in range(int(np.ceil(.55/lm[-1]))+6):
        _,_,r=v._worker_ell_sweep((e,T,list(lm),False,True))
        sums+=(2*e+1)*np.array([r[z][:3] for z in lm])
    val=sums[:,1:]*lm[:,None]
    slopes=np.diff(val,axis=0)/np.log(2)
    print(v.mult,"discrete ranks",sums[:,0].astype(int),"scaled entropies",val,"slopes",slopes)
    for power in (1.,.5):
        print("power",power,"intercept from 3 and 2 slopes",*[np.polyfit(lm[-k:]**power,slopes[-k:],1)[1] for k in (3,2)],flush=True)
