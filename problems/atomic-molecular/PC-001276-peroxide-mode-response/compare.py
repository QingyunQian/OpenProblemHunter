"""Verify mode conventions, displaced references and response errors."""
import numpy as np
import json
from pathlib import Path
def records(name):
    return [json.loads(l) for l in Path(name+'.txt').read_text().splitlines() if l.startswith('{')]
ref=sum([records('displaced'+str(i)) for i in range(3)],[])
v={(a['i'],a['h']):a['pv'] for a in ref}
assert len(v)==len(ref)==25
print('maximum scaled residual',max(a['final'] for a in ref))
print('center',v[-1,0])
def pair(i,h):
    return np.array([(v[i,h]-v[i,-h])/(2*h),
                     (v[i,h]+v[i,-h]-2*v[-1,0])/h**2])
def pred(name):
    a=sorted(records(name),key=lambda a:a['mode'])
    assert [t['mode'] for t in a]==list(range(6))
    return np.array([[t['P1'],t['P2'],t['P1alt'],t['partial']] for t in a])
p=pred('refined')
c=pred('corrected')
s=pred('stability')
b=np.array([pair(i,.04) for i in range(6)])
a=np.array([pair(i,.08) for i in range(6)])
r=(4*b-a)/3
d=np.load('modes-6-31gs.npz')
q,m=d['q'],d['modes']
perm=[1,0,3,2]
u=q[2]+q[3]-q[0]-q[1]
u/=np.linalg.norm(u)
U=2*np.outer(u,u)-np.eye(3)
assert np.linalg.norm((q-q.mean(0))@U-(q[perm]-q.mean(0)))<1.e-8
for i in range(6):
    odd=np.linalg.norm(m[i]@U+m[i,perm])<1.e-4
    defect=np.linalg.norm(m[i]@U-(-1 if odd else 1)*m[i,perm])
    print(i, 'odd' if odd else 'even','defect',defect)
    assert defect<1.e-4 and odd==(i in (2,5))
    print('P1 P2 frozen-tangent-P2 reference-1 reference-2 abs-differences',
          *['%.8f'%x for x in [*p[i,:2],p[i,3],*r[i],*abs(r[i]-p[i,:2])]])
    print('two difference scales',*a[i],*b[i])
for key,err in [('error',p[:,:2]-r),('unrefined',p[:,:2]-c[:,:2]),('step',p[:,:2]-s[:,:2]),
                ('test-step',b-r),('direct-1',p[:,2]-p[:,0]),
                ('frozen tangent-2',p[:,3]-r[:,1])]:
    print(key, 'max',abs(err).max(axis=0),'mean',abs(err).mean(axis=0))
print('position, signed modes, frequency')
for k in ['q','modes','freq']:print(k,d[k].tolist())
