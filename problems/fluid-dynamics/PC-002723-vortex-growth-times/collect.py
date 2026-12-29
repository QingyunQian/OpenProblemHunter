"""Convert sampled fields and core positions to scalar histories.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np,sys,hashlib
def core(pts):
    if len(pts)<7:return 0.,0.,0.
    b=np.sign(pts[:,0].sum())
    v=pts[pts[:,0]*b>0,1:]
    m=len(v)
    if m<7:return float(m),m/len(pts),0.
    delta=v[None,:,:]-v[:,None,:]
    delta-=np.rint(delta)
    d=delta[:,:,0]+1j*delta[:,:,1]
    D=abs(d)
    near=np.argsort(D,axis=1)[:,1:7]
    bonds=np.take_along_axis(d,near,axis=1)
    return float(m),m/len(pts),abs(np.mean(np.exp(6j*np.angle(bonds))))
def reduce_file(path):
    out=[]
    for line in path.open():
        row=np.fromstring(line,sep=' ')
        out.append([*row[:7],*core(row[7:].reshape(-1,3))])
    ans=np.array(out)
    assert ans.shape==(1601,10) and np.isfinite(ans).all()
    return ans
if __name__=='__main__':
    folder=Path(sys.argv[1])
    result={}
    for f in sorted(folder.iterdir()):
        if not f.name.startswith(('m.','r.')):continue
        result[f.name]=reduce_file(f)
        print(f.name,hashlib.sha256(f.read_bytes()).hexdigest(),
              np.round(result[f.name][-200:,[1,3,7,8,9]].mean(0),3),flush=True)
    np.savez_compressed(sys.argv[2],**result)
