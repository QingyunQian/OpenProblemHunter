import numpy as np
from scipy.optimize import linprog
for endpoints in [(1,100),(1,200),(.1,1000)]:
 f=np.geomspace(*endpoints,1200)
 for away in [0,1]:
    t=np.geomspace(.01,10000,241)
    if away:t=t[(t<8)|(t>24)]
    F=2.01**2/(f*(1+(f/15)**2))+.463**2/np.sqrt(f)
    A=1/(1+(f[:,None]/t)**2)/F[:,None]
    r=linprog(np.r_[np.zeros(len(t)),1],np.column_stack([np.vstack([A,-A]),-np.ones(2*len(f))]),np.r_[np.ones(len(f)),-np.ones(len(f))])
    print(endpoints,away,r.fun)
    if endpoints==(1,200) and away:
        print([(round(float(x),8),round(float(z),11))for x,z in zip(t,r.x) if z>0])
