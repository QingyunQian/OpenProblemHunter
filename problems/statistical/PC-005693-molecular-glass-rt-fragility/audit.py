from verify_all import load_dataset,analyze_model
from collections import defaultdict
from math import isfinite,log,exp
rows,_=load_dataset()
def split(x):
    a,b=x['tau_h1'],x['tau_h2']
    return max(a/b,b/a) if min(a,b)>0 else float('inf')
for x in rows:
    if (x['tag']=='poly_wca_P30' and x['T_target']<=.95) or (x['tag'].startswith('sbb') and x['T_target']==1.32):
        print(x['tag'],x['M'],x['T_target'],x['tau_at'],split(x))
for t in sorted(set(r['tag'] for r in rows)):
 for key in ('tau_at','tau_cm'):
    ok=defaultdict(list)
    for r in rows:
        if r['tag']==t and r[key]>0 and split(r)<=1.5 and r['t_prod']>=20*r[key] and not(t=='poly_wca_P30' and r['T_target']<=.95):
            ok[r['T_target']].append(r)
    seq=[]
    for T,gr in sorted(ok.items(),reverse=True):
        avg=dict(gr[0])
        avg[key]=exp(sum(log(z[key]) for z in gr)/len(gr))
        avg['T_mean']=sum(z['T_mean'] for z in gr)/len(gr)
        seq.append(avg)
    if len(seq)<6 or any(y[key]<=x[key] for x,y in zip(seq,seq[1:])):
        print(t,key,'insufficient or nonmonotone',len(seq))
        continue
    fits=[analyze_model(t,[z for j,z in enumerate(seq) if j!=i],key) for i in range(-1,len(seq))]
    def limits(k):
        y=[f[k] for f in fits if f and isfinite(f[k])]
        if not fits[0] or not isfinite(fits[0][k]):return 'NA'
        return '%.3f [%.3f,%.3f] %d/%d'%(fits[0][k],min(y),max(y),len(y),len(fits))
    print(t,key,len(seq),limits('m25'),limits('Ys25'))
