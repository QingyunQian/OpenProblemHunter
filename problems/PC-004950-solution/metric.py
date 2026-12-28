# SPDX-License-Identifier: Apache-2.0
import numpy as np
import check
ells=[80,140,210,310]
for args in [(520,8,2.e-6),(740,14,1.e-6)]:
    t=check.spectra(*args,ells=ells)
    cols=[]
    for ell,row in zip(ells,t):
        inv=np.linalg.inv(np.linalg.cholesky(row[0]))
        white=inv@row@inv.T
        cols.append(np.sqrt((2*ell+1)/2)*white.reshape(len(row),-1).T)
    x=np.vstack(cols)
    n=x[:,:4]
    for v in (x[:,7:].sum(1),x[:,4:7].sum(1)):
        coef=np.linalg.lstsq(n,v,rcond=None)[0]
        print(args,np.linalg.norm(v-n@coef)/np.linalg.norm(v))
