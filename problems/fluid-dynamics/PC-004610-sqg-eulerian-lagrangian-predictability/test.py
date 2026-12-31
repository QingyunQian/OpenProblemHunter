from pathlib import Path
import numpy as np
for suf,n in [('long',4),('inv',3)]:
 p=Path('data/T2_256_'+suf)
 def load(f):return np.genfromtxt(p/('twin_'+f+'.csv'),delimiter=',',names=True)
 ts=load("timeseries")
 t=ts[ts.dtype.names[0]][-1]
 e=load('eulerian_decorr_times')
 assert max(e['cnt50'])==n
 h=(e['tE50']*e['cnt50']+t*(n-e['cnt50']))/n
 print(suf,n,t)
 def capped(d):return np.interp(np.log(d),np.log(e['ell']),h)
 for l in load('fsle'):
    a,b,i,j=l['d_thresh'],l['d_next'],l['intr_tau'],l['twin_tau']
    if a<.10 or b>1.64:continue
    x=capped(b)-capped(a)
    print(*(round(q,5) for q in (a,b,x,i,j,i/x if x>1e-6 and i>0 else np.nan)))
