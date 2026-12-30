"""Independent geometry and log-energy check, on normalized coordinates."""
from pathlib import Path
from math import log, sqrt, fsum, isfinite
import sys
def calc(file,n):
    p=[]
    for line in file.read_text().splitlines():
        x,y,z=map(float,line.split())
        r=sqrt(x*x+y*y+z*z)
        assert abs(r-1)<2e-12
        p.append((x/r,y/r,z/r))
    assert len(p)==n
    gradient=[[0.,0.,0.] for _ in p]
    terms=[]
    for i,(x,y,z) in enumerate(p):
        for j in range(i):
            X,Y,Z=p[j]
            r2=(x-X)**2+(y-Y)**2+(z-Z)**2
            terms.append(-.5*log(r2))
            for k,delta in enumerate((x-X,y-Y,z-Z)):
                gradient[i][k]-=delta/r2
                gradient[j][k]+=delta/r2
    # Euler identity at each normalized site, p_i . grad_i = -(N-1)/2
    rms=sqrt(fsum((v+(n-1)*u/2)**2 for g,q in zip(gradient,p) for v,u in zip(g,q))/n)
    return fsum(terms),rms
data={}
for row in Path('trials.txt').read_text().splitlines():
    n,i,*v=row.split()
    n=int(n)
    if n<300:continue
    a=list(map(float,v))
    data.setdefault(n,[]).extend([('chain'+i,a[3],a[4]),('direct'+i,a[6],a[7])])
for row in Path('extras.txt').read_text().splitlines():
    n,i,e,r,k=row.split()
    assert n=='400' and int(k)>=0 and float(r)<1e-5
    data[400].append(('extra'+i,float(e),float(r)))
for n,lst in sorted(data.items()):
    best=min(lst,key=lambda t:t[1])
    filtered=sorted((e,i) for i,e,r in lst if i.startswith("chain"))
    print(n,"reference",best[0],"best chain",filtered[0],"chain gap",filtered[0][0]-best[1])
    for name,e,r in lst:
        if name!=best[0] and ('--all' not in sys.argv or not name.startswith('chain')):continue
        f=Path(name+'.xyz')
        u,v=calc(f,n)
        assert isfinite(v) and abs(u-e)<1e-8 and abs(v-r)<1e-9 and v<1e-5,(n,name,u,e,v,r)
        if name==best[0]:print("reference normalized energy and tangent rms",u,v)
    if '--all' in sys.argv:print("all chains checked",len(filtered))
