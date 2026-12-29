"""Assemble the earthquake-free panel from the public station, satellite and index files."""
import csv,subprocess,hashlib
from datetime import date,timedelta
from pathlib import Path
import netCDF4 as nc
import numpy as np
def get(f,url):
    p=Path(f)
    if not p.exists():
        q=p.with_suffix('.partial')
        subprocess.run(['curl','-fsSL','--retry','3','--max-time','650',url,'-o',str(q)],check=True)
        q.replace(p)
    return p
olr=get('olr.nc','https://downloads.psl.noaa.gov/Datasets/interp_OLR/olr.day.mean.nc')
quake=get('earthquakes.csv','https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=1981-01-01&endtime=2020-01-09&minlatitude=31.25&maxlatitude=36.25&minlongitude=-121.25&maxlongitude=-116.25&minmagnitude=5&eventtype=earthquake')
Kp=get('kp.txt','https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt')
K={}
for line in Kp.open(encoding="utf8"):
    if line.startswith("#") or not line.strip():continue
    a=line.split()
    k=list(map(float,a[7:15]))
    if min(k)>=0: K[date(*map(int,a[:3]))]=max(k)
Q=[date.fromisoformat(r['time'][:10]) for r in csv.DictReader(quake.open(encoding="utf8"))]
print('catalog',len(Q),'events',len(set(Q)),'days')
with nc.Dataset(olr) as f:
    tm=f['time']
    times=nc.num2date(tm[:],tm.units)
    y=np.argmin(abs(f['lat'][:]-33.93816))
    x=np.argmin(abs((f['lon'][:]+118.3866+180)%360-180))
    print('OLR grid point',f['lat'][y],f['lon'][x],times[0],times[-1])
    a=f['olr'][:,y,x]
    R={date(t.year,t.month,t.day):float(v) for t,v in zip(times,a) if not np.ma.is_masked(v)}
n=0
with open('panel.csv','w',encoding='utf8',newline='') as out:
    write=csv.writer(out)
    write.writerow(['date','olr','tmax','dew','slp','visibility','wind','precip','kpmax','wider_free'])
    for year in range(1981,2020):
        f=get(f'{year}.csv',f'https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{year}/72295023174.csv')
        for r in csv.DictReader(f.open(encoding='utf8')):
            d=date.fromisoformat(r["DATE"])
            assert r['STATION']=='72295023174'
            w=[float(r[field]) for field in ['MAX','DEWP','SLP','VISIB','WDSP','PRCP']]
            if d not in R or d not in K or any(x>=m for x,m in zip(w,[9999,9999,9999,999,999,99])):continue
            n+=1
            if any(0<=(t-d).days<=7 for t in Q):continue
            wider=int(not any(-1<=(t-d).days<=8 for t in Q))
            write.writerow([d,R[d],*w,K[d],wider])
print('complete days',n,'SHA256 panel',hashlib.sha256(Path('panel.csv').read_bytes()).hexdigest())
