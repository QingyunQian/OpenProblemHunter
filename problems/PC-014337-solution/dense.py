# SPDX-License-Identifier: Apache-2.0
"""Optional floating-point cross-check in the full computational basis."""
import json
from pathlib import Path
import numpy as np

def check(c):
    n=c['N']
    d=2**n
    r=np.array(c['R'],dtype=float).reshape(n+1,n+1)*1e-72
    H=np.eye(n+1)[[i.bit_count() for i in range(d)]]
    rho=H@r @ H.T
    rho/=np.trace(rho)
    ranks=[]
    cuts=[]
    for k in range(n//2+1):
        def pt(M):
            return M.reshape(2**k,-1,2**k,2**(n-k)).transpose(2,1,0,3).reshape(d,d)
        w,U=np.linalg.eigh(pt(rho))
        assert w[0]>-1.e-12
        pos=w>1.e-10
        assert max(abs(w[~pos]),default=0)<1.e-12
        ranks.append(sum(map(int,pos)))
        P=U[:,pos]@U[:,pos].T
        # Range intersection on arbitrary complex coefficient matrices.
        # Each column is vec(B^Gamma - P B^Gamma P).
        cols=[]
        for x in H.T:
            for y in H.T:
                A=pt(np.outer(x,y))
                cols.append((A-P@A@P).ravel())
        # Preserve the singular values of the stack via QR.
        cuts.append(np.linalg.qr(np.stack(cols,axis=1),mode='r'))
    w=np.linalg.svd(np.vstack(cuts),compute_uv=False)
    assert w[-2]>1.e-7 and w[-1]<1.e-8
    return tuple(ranks)

if __name__=="__main__":
    data=json.loads(Path(__file__).with_name("centers.json").read_text())
    seen=set()
    for case in data:
        r=check(case)
        print(r,flush=True)
        assert r not in seen
        seen.add(r)
    assert len(seen)==22
