# SPDX-License-Identifier: Apache-2.0
# Run on the city-mass GitHub tarball in archive.tgz.
import tarfile,json,collections,math,csv
import numpy as np
city={};hexes={}
with tarfile.open('archive.tgz') as f:
    for item in f:
        if '/cities_agg/country=' in item.name:
            for r in json.load(f.extractfile(item)):
                i=int(r['city_id'])
                assert i not in city
                city[i]=r
        elif '/hex/city=' in item.name:
            i=int(item.name.rsplit('=',1)[1].split('.')[0])
            hexes[i]=json.load(f.extractfile(item))
print('cities, grids',len(city),len(hexes))
def concentration(a):
    p=np.asanyarray(a)/sum(a)
    return [len(p),math.log(len(p)**.25/np.sum(p**.75))]
rows=[]
for i in sorted(city.keys()&hexes.keys()):
    c=city[i];N=c["pop_total"];Y=c["mass_total"]
    p=[];coarse=collections.defaultdict(float)
    for h in hexes[i]:
        u=float(h["population_2015"])
        assert u>=0
        ix=int(h['h3index'],16)
        assert (ix>>52)&15==7
        if u:
            p.append(u)
            coarse[ix>>27]+=u
    if not p:continue
    rows.append([i,c['country_iso'],c['lon'],N,Y,*concentration(p),*concentration(list(coarse.values())),sum(p)/N,sum(h['total_built_mass_tons'] for h in hexes[i])/Y])
print('matched, rows',len(rows),len(set(r[1] for r in rows)))
for j in (3,5,9,10):
    v=[r[j] for r in rows]
    print('quantiles',j,np.quantile(v,[0,.05,.5,.95,1]))
print(collections.Counter(r[1] for r in rows).most_common(18))
with open('sample.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('id iso lon N Y m D m6 D6 populationRatio massRatio'.split())
    for r in rows:w.writerow([f'{t:.10g}' if isinstance(t,float) else t for t in r])
