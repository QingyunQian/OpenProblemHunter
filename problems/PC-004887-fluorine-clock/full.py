# SPDX-License-Identifier: Apache-2.0
"""Full 10-spin fluorine core. No secular approximation or central-state projection in H."""
import numpy as np
from scipy import sparse as sp
from scipy.linalg import eigh
from host import B,F,ff,cf,cluster,spin,tensor,levels,center,frame

def compute(axis):
    r=cluster(10)
    n=len(r)
    N=2**n
    S=spin(.5)
    bath=[]
    for j in range(n):
        bath.append([sp.kron(sp.eye(2**j),sp.kron(op,sp.eye(2**(n-j-1))),format="csr") for op in S])
    base=-B*F*sum(frame(axis)[2,l]*a[l] for a in bath for l in range(3))
    fields=[0,0,0]
    for i in range(n):
        for k in range(3):
            for l in range(3):
                fields[k]+=cf*tensor(r[i])[k,l]*bath[i][l]
                for j in range(i):
                    base+=ff*tensor(r[i]-r[j])[k,l]*(bath[i][k]@bath[j][l])
    energies=[];states=[]
    for j,(s,mu,q) in enumerate(center):
        H,nu,U,ix,m=levels(j,1.,axis)
        Q=sp.kron(H-nu[ix]*np.eye(len(H)),sp.eye(N))+sp.kron(sp.eye(len(H)),base)
        for op,D in zip(spin(s),fields):
            Q+=sp.kron(op*(mu/s),D)
        assert np.max(np.abs((Q-Q.getH()).data),initial=0)<1e-6
        print("diagonalizing",j,Q.shape,flush=True)
        E,W=eigh(Q.toarray(order="F"),driver="evd",overwrite_a=True,check_finite=False)
        part=sum(U[k,ix].conj()*W[k*N:(k+1)*N] for k in range(len(H)))
        ov=np.sum(abs(part)**2,axis=0)
        keep=ov>.5
        assert keep.sum()==N
        residual=np.linalg.norm(Q@W[:,keep]-W[:,keep]*E[keep])/np.sqrt(N)
        assert residual<.0001
        print(j,"min purity %.10f excluded trace %.7g"%(ov[keep].min(),1-ov[keep].mean()),flush=True)
        energies.append(E[keep])
        states.append(part[:,keep])
        del E,W,Q,part
    freq=energies[1][:,None]-energies[0][None,:]
    p=abs(states[1].conj().T@states[0])**2/N
    assert 1-1.e-5<p.sum()<=1+1.e-12
    print("carrier missing weight %.7g center_Hz %.7g"%(1-p.sum(),(p*freq).sum()/p.sum()))
    np.savez("core%d.npz"%axis,w=p.ravel(),freq=freq.ravel())

if __name__=="__main__":
    import sys
    compute(int(sys.argv[1]))
