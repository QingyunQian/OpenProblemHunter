"""Small-cycle regression checks with raw matrix multiplication, independent
of the subset transformation and its local column expansion. Needs NumPy."""
import json
from pathlib import Path
import numpy as np
from itertools import product

def charge(n,terms,w):
    mask=(1<<n)-1
    ix={v:i for i,v in enumerate(w)}
    out=np.zeros((len(w),len(w)),dtype=np.int64)
    def rot(v):
        return (v>>1)|((v&1)<<(n-1))
    for s,c in terms.items():
        assert len(s)<=n
        l=sum(1<<i for i,h in enumerate(s) if h in 'UX')
        r=sum(1<<i for i,h in enumerate(s) if h in 'DX')
        for v in w:
            if v&(l|r)!=r:continue
            u=(v & ~r)|l
            if u not in ix:continue
            a,b=u,v
            for _ in range(n):
                out[ix[a],ix[b]]+=c
                a,b=rot(a),rot(b)
    return out

def main():
    if not __debug__:raise RuntimeError
    root=Path(__file__).resolve().parent
    terms=[json.loads((root/name).read_text())['terms'] for name in
           ['minus.json','charge9_1.json','charge9_-1.json','charge10_1.json','charge10_-1.json']]
    for n in (11,12,13):
        w=[u for u in range(1<<n) if not (u&(u<<1) or u&1 and u>>(n-1))]
        a=np.array(w)
        dis=(a[:,None]&a)==0
        t=dis*np.array([(-1)**u.bit_count() for u in w],dtype=np.int64)
        mats=[]
        for q in terms:
            assert len(w)*n*sum(abs(c) for c in q.values())<2**60
            m=charge(n,q,w)
            assert np.array_equal(t@m,m@t)
            assert not np.array_equal(dis@m,m@dis)
            mats.append(m)
        assert not np.array_equal(mats[0]@mats[1],mats[1]@mats[0])
        print('N',n,'states',len(w),'five raw transfer checks, z=1 controls and nonzero bracket PASS')
if __name__=='__main__':main()

