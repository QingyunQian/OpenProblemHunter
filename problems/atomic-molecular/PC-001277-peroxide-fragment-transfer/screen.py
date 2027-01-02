"""Two fixed electronic features and a training-only least squares solve."""
import numpy as np
from scipy.linalg import block_diag, eigh, solve as linear
from fragment import symbols, solve, atom, load, BASIS
import json

def features(x, details=False):
    mf=solve(x)
    m=mf.mol
    pieces=[atom(t) for t in symbols]
    shifts,operators=zip(*pieces)
    ca,cb=m.sph2spinor_coeff()
    f=mf.get_fock()
    spinfree=ca.conj().T@f@ca+cb.conj().T@f@cb
    h=spinfree+block_diag(*shifts)
    s=m.intor('int1e_ovlp_spinor')
    energies,c=eigh(h,s)
    n=m.nelectron
    assert energies[n]-energies[n-1]>.01
    def contract(occ):
        vals=[]
        for w,(_,_,a,b) in zip(operators,m.aoslice_2c_by_atom()):
            direct=occ[a:b]
            projected=linear(s[a:b,a:b],s[a:b]@occ,assume_a='pos')
            vals.append([np.vdot(p,w@p).real*1.e21 for p in (direct,projected)])
        return np.array(vals)
    z=contract(c[:,:n])
    if details:
        z0=contract(eigh(spinfree,s)[1][:,:n])
        return z,z0
    return np.sum(z,axis=0)

def training(data,verbose=False):
    q,m,_=load()
    X=[]
    Y=[]
    for t in (0.,-.35,.35):
        row=data[0,t,'base']
        vals=features(q+t*m[0])
        assert abs(vals[0]-row['model'])<.002
        X.append(vals)
        Y.append(row['pv'])
    co=np.linalg.lstsq(X,Y,rcond=None)[0]
    if verbose:
        print('train 0 -0.35 +0.35',np.array(X),Y)
        print('coefficients, condition',co,np.linalg.cond(X))
    return co

def datafile(*files):
    data={}
    for file in files:
        with open(file) as fd:
            for line in fd:
                if not line.strip():continue
                row=json.loads(line)
                if row['check']!='model':
                    data[row['mode'],row['step'],row['check']]=row
    return data

if __name__=='__main__':
    rows=datafile('pilot1.log')
    coeff=training(rows,True)
    q,m,_=load()
    for t in (0.,-.1,.1):
        vals=features(q+t*m[0])
        print(t,vals,vals@coeff,rows[0,t,'base']['pv'])
    print('site and spin-free control',features(q,True))
