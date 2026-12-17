"""Independent cover audit via tensor interpolation at endpoints and midpoints."""
from itertools import product, combinations
from pathlib import Path

unit=2**15
scale=10**10
E=list(combinations('ABCPQ',2))
step=(1,3,9,27)
def ensure(x,tag):
    if not x:raise ArithmeticError(tag)
def coeffs(a):
    # Start with actual residuals sampled on the tensor grid.
    # Each sweep doubles the scale, including endpoint entries.
    for d in step:
        for j in range(0,81,3*d):
            for i in range(j,j+d):
                l,m,r=a[i],a[i+d],a[i+2*d]
                a[i],a[i+d],a[i+2*d]=2*l,4*m-l-r,2*r
    return min(a)
def audit(path,row):
    base=[5*unit//2,0,5*unit//2,0]
    radii=[5*unit//2,2*unit,5*unit//2,2*unit]
    for n,s in enumerate(path):
        k=n%4
        ensure(radii[k]%2==0,'dyadic')
        radii[k]//=2
        base[k]+=(2*int(s)-1)*radii[k]
    if not row:
        ref=[207860046652308377,-89557841887426977,357569763764422033,98527684491225857]
        for x,h,c in zip(base,radii,ref):
            ensure(abs(x*10**17-c*unit)+h*10**17<=36*10**14*unit,'core')
        return
    ensure(len(row) in (25,50),'row size')
    values=list(product((-1,0,1),repeat=4))
    loc=[]
    for vec in values:
        a,b,c,d=[x+h*s for x,h,s in zip(base,radii,vec)]
        loc.append(dict(A=(0,-unit),B=(0,unit),C=(5*unit,0),P=(a,b),Q=(c,d)))
        if len(row)==50:
            ensure(a>0 and c>0 and (d+unit)*a>(b+unit)*c and (b-unit)*c<(d-unit)*a,'strict crossing')
    for start in range(0,len(row),25):
        fields=row[start:start+25]
        u=[]
        for s,t,w,z in values:
            vals=[]
            for j in range(0,25,5):
                a,b,c,d,e=fields[j:j+5]
                vals.append(a+b*s+c*t+d*w+e*z)
            o,p,q,r,h=vals
            u.append(dict(A=(0,0),B=(0,0),C=(o,217895530000),P=(p,q),Q=(r,h)))
        for i,j in E:
            if i+j=='AB' or (len(row)==50 and i+j==('BP' if start else 'AQ')):continue
            plus=[];minus=[];identical=True
            for g,t in zip(loc,u):
                a,b=g[i];c,d=g[j]
                x,y=t[i];z,w=t[j]
                if (x,y)!=(z,w):identical=False
                length=scale*((a-c)**2+(b-d)**2)
                dot=unit*((a-c)*(x-z)+(b-d)*(y-w))
                plus.append(length+dot)
                minus.append(length-dot)
            if not identical:
                ensure(coeffs(plus)>=0 and coeffs(minus)>=0,(path,i,j))
def partition(rows):
    # Exact scaled volume of the intersection with x_P<=x_Q and y_P<=0.
    # Sum only prefix-free cells, so additivity is exact. Use twice the volume.
    total=0
    for path in rows:
        ensure(all(path[:i] not in rows for i in range(len(path))),'prefix')
        box=[[0,5*unit],[-2*unit,2*unit],[0,5*unit],[-2*unit,2*unit]]
        for i,s in enumerate(path):
            x=box[i%4]
            x[1-int(s)]=sum(x)//2
        (a,b),(c,d),(e,f),(g,h)=box
        # twice integral_a^b [(f-x)_+ - (e-x)_+] dx
        area=max(0,f-a)**2-max(0,f-b)**2-max(0,e-a)**2+max(0,e-b)**2
        total+=area*max(0,min(0,d)-c)*(h-g)
    ensure(total==200*unit**4,'volume')
if __name__=='__main__':
    data=Path(__file__).with_name('cover.txt').read_text().splitlines()
    rows={r.split()[0]:list(map(int,r.split()[1:])) for r in data}
    ensure(len(rows)==len(data) and all(set(p)<=set('01') for p in rows),'rows')
    partition(rows)
    print('Exact clipped volume 100 verified by integration')
    for p,r in rows.items():audit(p,r)
    print('PASS: full tensor audit for',len(rows),'cells')
