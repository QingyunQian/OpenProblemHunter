import json,math,numpy as np
d=json.load(open('../release/submission/submission.json'))['tiers']['tier3_ghz8_robust']
A=[]
for t,om,ph,de in zip(*[d[k] for k in ('dt','omega','phi','delta')]):
    diag=np.array([sum(12/(j-i)**6 for j in range(8) for i in range(j) if (w>>i)&(w>>j)&1)-de*w.bit_count() for w in range(256)])
    diag-=(diag.max()+diag.min())/2.
    count=max(1,math.ceil(t*(np.max(abs(diag))+4*om*1.03)/1.2))
    A.append(np.r_[t*diag/count,t*om/2*math.cos(ph)/count,t*om/2*math.sin(ph)/count,count])
B=np.ones((2048,64))
B[:1001]+=np.linspace(-.025,.025,1001)[:,None]
# A second family with a deterministic bias and independent signed segment changes.
B[1001:]+=np.where(np.arange(1047)[:,None]%2==0,-.02,.02)+.00002*np.random.default_rng(90121).choice([-1,1],(1047,64))
np.r_[np.array(A).ravel(),B.ravel()].astype('<f8').tofile('inputs.bin')
print('total subdivisions',sum(t[-1] for t in A))
