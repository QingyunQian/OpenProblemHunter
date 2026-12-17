"""Use both versions of the pinned proposal's coefficient enumeration.
Usage: python3 replay.py path/to/elliptic sturm 6501 6537 4
Only the input coefficient sieve depends on the upstream code.
"""
from pathlib import Path
from math import comb, factorial, prod
import hashlib,sys,multiprocessing,io,contextlib
def need(x,why):
    if not x: raise ValueError(why)
def sturm_path(d):
    import sturm
    a=5+2*(d&1)
    p=8*a
    q=4*(495+a*a)
    s=2*(6*(19635-2*d)+1485*a+a**3)
    E=[1,-p,(p*p-q)//2,(-p**3+3*p*q-2*s)//6]
    sizes=[]
    def extend(hist):
        if len(hist)==17:
            m=sturm.powers(hist)
            if any(hist[8:]) or (m[4]%128==m[5]%128==m[6]%256==0):
                yield hist
            return
        k=len(hist)-4
        for step in sturm.children(hist):
            if k==len(sizes):sizes.append(0)
            sizes[k]+=1
            yield from extend(step)
    return list(extend(E)),sizes
def run(z):
    d,path,method=z
    sys.path.insert(0,path)
    if method=='sturm':
        raw,sizes=sturm_path(d)
    else:
        import sieve
        with contextlib.redirect_stdout(io.StringIO()) as stream:
            raw=sieve.sieve(d)
        sizes=[int(x) for x in stream.getvalue().split('[')[1].split(']')[0].split(',')]
    rows=sorted(tuple(c[:max(i for i,x in enumerate(c) if x)+1]) for c in raw)
    return d,sizes,rows
if __name__=='__main__':
    root,method,start,end,workers=sys.argv[1:]
    need(method in ('sieve','sturm'),'method')
    jobs=[(d,root,method) for d in range(int(start),int(end)+1)]
    with multiprocessing.Pool(int(workers)) as pool:
        for d,sizes,rows in pool.imap_unordered(run,jobs):
            print(d,','.join(map(str,sizes)),len(rows),*[' '.join(map(str,c)) for c in rows],sep='|',flush=True)
