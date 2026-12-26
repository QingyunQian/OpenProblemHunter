# SPDX-License-Identifier: Apache-2.0
# Re-extract the subset. Supply reweighting.zip as rw.zip from the DOI in README.md.
import hashlib,io
assert hashlib.md5(open('rw.zip','rb').read()).hexdigest()=='3b46fdc51bfebe61aff1fe731ab93220'
from zipfile import ZipFile
import numpy as np
z=ZipFile('rw.zip')
def get(ty,N,suf=""):
    return z.read('reweighting/responses/%s_rs_3.23_theta_1.0_N_%d_xi_1.0_fermion_P_50%s.res'%(('LFC_linear_UEG_sum_k' if ty=='g' else 'quadratic_density_response_coeffs_UEG'),N,suf))
with open('subset.dat','w') as f:
    for N,s in [(14,''),(14,'_ITCF'),(20,''),(34,'')]:
        g,q=(np.loadtxt(io.BytesIO(get(t,N,s))) for t in 'gq')
        g=g[np.argsort(g[:,0])][:4]
        step=2*np.pi/(3*np.pi**2*N)**(1/3)
        assert np.max(abs(g[:,0]-step*np.sqrt(np.arange(1,5))))<2e-5
        print(N,s or 'rew',file=f)
        for row in g:print(*row,file=f)
        sub=[]
        for i,v in enumerate(q):
            k=np.rint(v[:6]/step).astype(int)
            h=k.reshape(2,3)
            if not np.isfinite(v[:8]).all():continue
            if max(abs(v[:6]-step*k))>2e-4:continue
            sides=[a @ a for a in (h[0],h[1],h.sum(axis=0))]
            if min(sides)>0 and max(sides)<=4:sub.append((i,*k,*v[6:8]))
        print(len(sub),file=f)
        for x in sub:print(*x,file=f)
