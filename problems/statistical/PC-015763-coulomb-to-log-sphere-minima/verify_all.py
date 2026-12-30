"""Count directly from the C++ optimizer output, including failed trials."""
from pathlib import Path
from math import isfinite
from sys import argv
data={}
for line in Path(argv[1] if len(argv)>1 else 'trials.txt').read_text().splitlines():
    n,i,*a=line.split()
    n,i=int(n),int(i)
    a=list(map(float,a))
    assert len(a)==9 and all(isfinite(x) for x in a)
    assert i not in data.setdefault(n,{})
    data[n][i]=a
assert set(data)=={60,100,160,300,360,400}
for n,rows in sorted(data.items()):
    start=157630000+1000*n
    count=120 if n<=160 else 160 if n==300 else 96
    assert sorted(rows)==list(range(start,start+count))
    def good(x,j):
        return x[j+2]>=0 and 0<=x[j+1]<1e-5
    valid=[x for x in rows.values() if good(x,0) and good(x,3)]
    direct=[x[6] for x in rows.values() if good(x,6)]
    assert valid and direct
    direct_best=min(direct)
    best=min(direct_best,min(x[3] for x in valid))
    print(n,'valid relaxation and direct',len(valid),len(direct),'min combined / direct',best,direct_best)
    for tol in (1e-7,1e-6,1e-5):
        cells=[]
        for x in sorted(valid,key=lambda x:x[0]):
            if not cells or x[0]-cells[-1][0][0]>tol:cells.append([])
            cells[-1].append(x)
        def hit(x):
            return x[3]<=best+tol
        print('tol, hits, cells, any hit, all hit, direct floor survivors',tol,
              sum(map(hit,valid)),len(cells),sum(any(map(hit,c)) for c in cells),
              sum(all(map(hit,c)) for c in cells),sum(x[3]<=direct_best+tol for x in valid))
