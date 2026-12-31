"""Fixed-basis sensitivity diagnostic. No converged cavity prediction."""
import numpy as np
import scipy
import salt2d_solver as salt
print('NumPy',np.__version__,'SciPy',scipy.__version__)
print('kaR gridfactor SVEA active median solver_res phase_res')
for ka,n,w,nr,nt,factors in [(10.,16,6.,32,98,[1,2,3]),(20.,26,5.2,42,130,[1,2])]:
    eps,_,fill=salt.generate_scatterers_full_disk(seed=11,fill=.2,a_s=.75/ka,n_s=1.2)
    for mult in factors:
        eng=salt.BesselCFEngine(eps,k_ref=ka,n_ref=np.sqrt(1+fill*(1.2**2-1)),
            q_window=(ka-w,ka+w),Nr_quad=nr*mult,Nth_quad=nt*mult,n_out=1.)
        kms,phi,aw,ef=eng.solve_cf(ka,n_cf=n,center_k=ka-1.25j)
        for approx in (False,True):
            s=salt.run_salt_pump_sweep(kms,phi,aw,ef,k_a=ka,gamma_perp=.55,
              pump_ratios=(2.,),n_steps_max=10,svea=approx)['snapshots'][2.]
            modes=s['modes']
            print(int(ka),mult,approx,len(modes),format(np.median([m['ratio'] for m in modes]),'.7f'),
               format(s['res'],'.2g'),format(max(m['id_err'] for m in modes),'.2g'),flush=True)
