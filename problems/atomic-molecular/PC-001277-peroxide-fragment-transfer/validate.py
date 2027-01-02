"""Check the split and predictions. Use '6-31g*' as the first argument."""
import sys,json
from pathlib import Path
import numpy as np
from isotopes import build,design,trials,datafile,features,atom
assert __debug__
z=json.loads(Path('frozen.json').read_text())
assert sys.argv[1]==z['basis']=='6-31g*'
q=np.array(z['q'])
m=np.array(z['modes']['HH'])
dev=datafile('pilot1.log','holdout.log')
ref=[json.loads(r) for r in Path('transfer.log').read_text().splitlines()]
assert len(dev)==17 and len(ref)==12
b,cond=build(dev,q,m)
print('parameters',b,'condition',cond)
assert np.allclose(b,z['params'],rtol=2e-5,atol=1e-5)
w,v=features(q,True)
print('site features, no relativistic correction control',w,v)
assert np.max(abs(v))<1e-4
for name in ['O','H']:
    so,weak=atom(name)
    assert np.max(abs(weak-weak.T.conj()))<1.e-27
    assert np.max(abs(so-so.T.conj()))<1.e-8
    print(name,'dimension',len(so),'max absolute shift and weak element',
          np.max(abs(so)),np.max(abs(weak)))
y0=dev[0,0.,'base']['pv']
p0=design(q,q)@b
print('equilibrium predicted reference',p0,y0)
print('development and interpolation, index step predicted reference')
for (i,t,h),row in sorted(dev.items()):
    if h=='base':
        x=q+t*m[i]
        print(i,t,design(q,x)@b,row['pv'])
print('Pseudoscalar mirror at equilibrium',design(q,q*[1,-1,1])@b,dev[0,0.,'mirror']['pv'])
assert abs(design(q,q*[1,-1,1])@b+p0)<.001 and abs(y0+dev[0,0.,'mirror']['pv'])<.001
print('change on tightening solver',dev[0,.1,'tight']['pv']-dev[0,.1,'base']['pv'])
for row in ref+list(dev.values()):
    assert abs(row['pv']-sum(row['sites']))<1.e-8
    assert abs(row['pv']-row['quad6'])<1.e-6
print('blind, label index/coordinate step predicted reference predicted-change true-change')
rows=[]
assert len(z['predictions'])==12
train=[q+i*m[j] for j,i in [(0,0),(0,.35),(0,-.35),(1,.15),(1,-.15)]]
for params,row,pred in zip(trials(),ref,z['predictions']):
    tag,i,t=params
    for obj in (row,pred):
        assert (obj['tag'],obj['i'],obj['t'])==params
    x=q+i*m[0]+t*m[1] if tag=='mix' else q+t*np.array(z['modes'][tag][i])
    assert min(np.linalg.norm(x-a) for a in train)>1e-4
    assert np.max(abs(x-pred['x']))<1e-10
    vals=design(q,x)
    assert np.max(abs(vals-pred['features']))<1e-4
    p=pred['prediction']
    assert abs(vals@b-p)<.002
    y=row['pv']
    print(tag,i,t,'%.6f %.6f %.6f %.6f'%(p,y,p-p0,y-y0))
    rows.append([p,y,vals[0]])
p,y,raw=np.array(rows).T
def metrics(label,err):
    print(label,'MAE RMSE Max',*[round(a,6) for a in
         (np.mean(abs(err)),np.sqrt(np.mean(err**2)),np.max(abs(err)))])
metrics('total',p-y)
metrics('delta',(p-p0)-(y-y0))
metrics('torsion', (p-y)[[0,1,4,5]])
metrics('second mode', (p-y)[[2,3,6,7]])
metrics('combined',(p-y)[8:])
metrics('constant equilibrium',y0-y)
metrics('uncalibrated raw',raw-y)
metrics('equilibrium scaled raw',raw*y0/w[:,0].sum()-y)
print('largest relative error',max(abs((p-y)/y)))
print('signs of changes correct',sum((p-p0)*(y-y0)>0),len(p))
print('frequency cm-1, OO and signed dihedral sensitivities per mass coordinate')
def internal(x):
    a,b,h,k=x
    e=(b-a)/np.linalg.norm(b-a)
    x=h-a-e*np.dot(h-a,e)
    z=k-b-e*np.dot(k-b,e)
    return np.linalg.norm(b-a),np.arctan2(e@np.cross(x,z),x@z)
for label in ('HH','DD','HD'):
    for i in (0,1):
        u=np.array(z['modes'][label][i])
        df=(np.array(internal(q+.00001*u))-internal(q-.00001*u))/.00002
        print(label,i,round(z['frequencies'][label][i],4),df)
assert max(abs(p-y))<40 and np.mean(abs(p-y))<np.mean(abs(y0-y))
print('PASS')
