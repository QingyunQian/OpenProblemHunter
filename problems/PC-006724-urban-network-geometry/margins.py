"""Rebuild the municipality-only control table from the 2021 LODES/Gazetteer files."""
from pathlib import Path
import csv,sys,re
import numpy as np
import pandas as pd
root=Path(sys.argv[1])
def key(s):
    return re.sub('[^A-Z]','',s.upper()).replace('MOUNT','MT').replace('MANCHESTERBYTHESEA','MANCHESTER')
x=pd.read_csv(root/'ma_xwalk.csv.gz',usecols=['tabblk2020','ctycsubname'],dtype=str).set_index('tabblk2020')
o=pd.read_csv(root/'ma_od_main_JT01_2021.csv.gz',usecols=['h_geocode','w_geocode','S000'],dtype={'w_geocode':str,'h_geocode':str})
o['town']=o.w_geocode.map(x.ctycsubname).str.split(' (',regex=False).str[0].str.replace(' (?:Town )?(?:city|town)$','',regex=True).map(key)
assert o.town.notna().all()
g={key(re.sub(' (?:Town )?(?:city|town)$','',t['NAME'])):t for t in csv.DictReader(open(sys.argv[2],encoding='latin1'),delimiter='\t')if t['USPS']=='MA'}
rows={key(t['city']):t for t in csv.DictReader(open('joint.csv'))}
rng=np.random.default_rng(6724)
out=[]
for code,part in o.groupby('town',sort=True):
    city=code
    r=rows[city]
    assert int(r['edges'])==len(part)
    area=int(g[code]['ALAND'])/1e6
    assert area>0
    counts=part.S000.to_numpy()
    h=np.repeat(pd.factorize(part.h_geocode)[0].astype('int64'),counts)
    w=np.repeat(pd.factorize(part.w_geocode)[0].astype('int64'),counts)
    m=w.max()+1
    assert len(np.unique(m*h+w))==len(part)
    sh=[]
    for t in range(24):
        v=rng.permutation(w)
        assert np.array_equal(np.bincount(v),np.bincount(w))
        sh.append(len(np.unique(m*h+v)))
    out.append([r['city'],area,len(h),*sh])
assert len(out)==len(rows)==351
with open('controls.csv','w') as f:
    z=csv.writer(f,lineterminator='\n')
    z.writerow(['city','area','jobs']+['s'+str(t)for t in range(24)])
    z.writerows(out)
