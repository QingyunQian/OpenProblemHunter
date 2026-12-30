"""Use the included measurements or regenerate them from the original geodata."""
from pathlib import Path
import csv,sys,subprocess
import numpy as np
from scipy.stats import t as student
if '--raw' in sys.argv:
    subprocess.run([sys.executable,'measure.py'],check=True)
rows=list(csv.DictReader(Path('boxes.csv').open(encoding='utf8')))
assert len({r['id'] for r in rows})==len(rows)==67
country=np.array([r['country'] for r in rows])
def D(k):return np.array([float(r[k]) for r in rows])
N=D("population")
L=D("street_m")
mean_h=D('mean_levels')
max_h=D('max_levels')
assert np.all((mean_h>=1)&(mean_h<=max_h)&(max_h>1))
# An ascending physical scale gives a negative box-count slope.
def dimension(name,ks=(1,2,4,8,16)):
    X=np.log(ks); X-=X.mean()
    Y=np.log(np.array([D(name+str(k)) for k in ks]))
    Y-=Y.mean(0)
    return -X@Y/(X@X),(X@Y)**2/(X@X)/(Y*Y).sum(0)
di,ri=dimension("street")
dpp,rp=dimension("pop")
vert=np.log(mean_h)/np.log(max_h)
dp=dpp+vert
ratio=di/dp
alts=[di/(dpp+np.log(mean_h)/np.log(max_h*2)),di/(dimension("pop1")[0]+vert)]
for scales in [(1,2,4,8),(2,4,8,16)]:
    alts.append(dimension("street",scales)[0]/(dimension("pop",scales)[0]+vert))
print("min R2, min coverage, raster/official N quantiles",ri.min(),rp.min(),D("height_coverage").min(),
      np.quantile(D('raster_population')/N,[0,.5,1]))
def fmt(*a):return " ".join(f"{v:.5f}" for v in a)
for i in np.argsort(-N):
    if N[i]>=500000:print(country[i],rows[i]['city'],N[i],fmt(di[i],dpp[i],vert[i],dp[i],ratio[i],alts[0][i]))
def stats(ind,pop=N):
    x=np.log(pop[ind]);x-=x.mean()
    slope=x@np.log(L[ind])/(x@x)
    return np.array([slope,ratio[ind].mean(),slope-ratio[ind].mean()])
def jack(ind,pop=N):
    b=stats(ind,pop)
    f=np.array([stats(np.delete(ind,j),pop) for j in range(len(ind))])
    V=np.cov(f.T,ddof=0)*(len(ind)-1)
    return b,np.sqrt(V.diagonal())
for minimum in [130000,250000,500000,1000000]:
    for c in ["MAR","ESP"]:
        ix=np.flatnonzero((country==c)&(N>=minimum))
        if len(ix)<3:continue
        b,e=jack(ix)
        h=e*student.ppf(.975,len(ix)-1)
        print('sample',minimum,c,len(ix),'slope ratio gap',fmt(*b),'widths',fmt(*h),'alt ratios',fmt(*(z[ix].mean() for z in alts)),'raster-slope',fmt(stats(ix,D("raster_population"))[0]))
# Match without replacement by minimizing |log population gap|.
from scipy.optimize import linear_sum_assignment
for minimum in [130000,250000,500000]:
    i=np.flatnonzero((country=="MAR")&(N>=minimum))
    j=np.flatnonzero((country=="ESP")&(N>=minimum))
    w=np.abs(np.log(N[i,None]/N[j]))
    # First maximize the number of pairs within the caliper. Then minimize distance.
    a,b=linear_sum_assignment(np.where(w<=np.log(1.35),w,1000.0))
    keep=w[a,b]<=np.log(1.35)
    u,v=i[a[keep]],j[b[keep]]
    g=ratio[u]-ratio[v]
    width=student.ppf(.975,len(g)-1)*g.std(ddof=1)/np.sqrt(len(g))
    print('pairs',minimum,len(g),'MAR ESP diff width max-size-ratio',fmt(ratio[u].mean(),ratio[v].mean(),g.mean(),width,np.maximum(N[u]/N[v],N[v]/N[u]).max()),'alt gaps',fmt(*((z[u]-z[v]).mean() for z in alts)))
    if minimum==500000:print([(rows[s]['city'],rows[t]['city']) for s,t in zip(u,v)])

from scipy.optimize import brentq
for c in ['MAR','ESP']:
    ix=(country==c)&(N>=500000)
    def proxy(t):
        return (di/(dpp+np.log(mean_h)/np.log(max_h*t)))[ix].mean()
    print(c,'base, 8 percent, multiplier for 0.79, 0.82',proxy(1),proxy(1.08),*[brentq(lambda t:proxy(t)-target,1,1000) for target in [.79,.82]])
