"""Independent lower certificate. No import from verify.py. Python 3.10+."""
import json,sys,itertools as it
from math import gcd

def certify(path):
    total=0
    distinct=set()
    for line in open(path):
        count,zeros,s,g=json.loads(line)
        m,a=len(g),len(g[0])
        if not (all(len(h)==a and all(min(c)==0 for c in zip(*h)) for h in g)
                and gcd(*s,*(i for h in g for v in h for i in v))==1):
            raise ValueError('encoding')
        # A different order on objects and the inverse action work equally well.
        seen=set()
        for p in it.permutations([0,1,2]):
            for flip in range(8):
                idx=[flip^sum(((b>>i)&1)<<p[i] for i in range(3)) for b in range(8)]
                def tr(v): return bytes().join(int(v[i]).to_bytes(8,'big') for i in idx)
                seen.add((tuple(sorted(tuple(sorted(tr(v) for v in h)) for h in g)),tr(s)))
        if min(seen) in distinct:
            raise ValueError('duplicate')
        distinct.add(min(seen))
        c=len(seen)*len(set(it.permutations(tuple(map(str,g)))))
        for h in g:
            c*=len(set(it.permutations(tuple(map(tuple,h)))))
        if c!=count:
            raise ValueError('orbit')
        total+=c
        # Reconstruct the function by 4 cube values and single changes.
        def val(u,b):return s[b]+sum(h[j][b] for h,j in zip(g,u))
        def aff(u):
            return [val(u,0)]+[val(u,b)-val(u,0) for b in (1,2,4)]
        h=aff([a-1]*m)
        for i in range(m):
            for j in range(a-1):
                u=[a-1]*m
                u[i]=j
                h.extend(x-y for x,y in zip(aff(u),h[:4]))
        if not any(h):raise ValueError("zero")
        rows={}
        nt=0
        for b in range(8):
            bits=[0]+[i+1 for i in range(3) if b>>i&1]
            for u in it.product(range(a),repeat=m):
                pos=[0]+[1+i*(a-1)+j for i,j in enumerate(u) if j<a-1]
                cols=[4*i+j for i in pos for j in bits]
                z=sum(h[i] for i in cols)
                if z!=val(u,b) or z<0:raise ValueError('validity')
                if z:continue
                nt+=1
                if len(rows)==len(h)-1:continue
                r={k:1 for k in cols}
                while r:
                    j=max(r)
                    if j not in rows:
                        inv=pow(r[j],-1,65537)
                        rows[j]={i:(v*inv)%65537 for i,v in r.items()}
                        break
                    t=r[j]
                    for i,y in rows[j].items():
                        v=(r.get(i,0)-t*y)%65537
                        if v:r[i]=v
                        else:r.pop(i,None)
        if nt!=zeros or len(rows)!=len(h)-1:raise ValueError('rank')
    print(path,m,a,len(distinct),total,"OK")

for path in sys.argv[1:] or ['representatives.jsonl']:
    certify(path)
