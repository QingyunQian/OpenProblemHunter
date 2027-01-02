"""Frozen geometry transfer for peroxide torsion and O-O stretching."""
from screen import *
from pyscf.hessian import thermo, rhf
import itertools
from pathlib import Path
from fragment import reference
h1,h2,o16=1.007825,2.014102,15.994915
def isotope_modes(q):
    mf=solve(q)
    fc=rhf.Hessian(mf).kernel()
    out={}
    for name,t1,t2 in [('HH',h1,h1),('DD',h2,h2),('HD',h1,h2)]:
        masses=np.array([o16,o16,t1,t2])
        res=thermo.harmonic_analysis(mf.mol,fc,mass=masses)
        modes=res['norm_mode'].copy()
        for u in modes:
            if u.ravel()[np.flatnonzero(abs(u.ravel())>.5*np.max(abs(u)))[0]]<0:
                u*=-1
        assert np.allclose(np.einsum('ika,jka,k->ij',modes,modes,masses),np.eye(6),atol=1e-8)
        out[name]=(res['freq_wavenumber'].real,modes)
    return out

def design(q,x):
    vals=features(x)
    dr=np.linalg.norm(x[0]-x[1])-np.linalg.norm(q[0]-q[1])
    return np.r_[vals,dr*vals[1]]
def build(data,q,m):
    train=[(0,0.),(0,-.35),(0,.35),(1,-.15),(1,.15)]
    X=np.array([design(q,q+t*m[i]) for i,t in train])
    y=np.array([data[i,t,'base']['pv'] for i,t in train])
    return np.linalg.lstsq(X,y,rcond=None)[0], np.linalg.cond(X)

def trials():
    for label in ('DD','HD'):
        for mode,amp in ((0,.24),(1,.10)):
            for t in (-amp,amp):
                yield label,mode,t
    for a,b in ((-.18,-.08),(-.18,.08),(.18,-.08),(.18,.08)):
        yield 'mix',a,b

def predict():
    q,m,_=load()
    sets=isotope_modes(q)
    assert np.allclose(sets['HH'][1],m,atol=1e-7)
    data=datafile('pilot1.log','holdout.log')
    b,c=build(data,q,m)
    print('three coefficients',b,'condition number',c)
    print('modes',[(k,sets[k][0][:2].round(4)) for k in sets])
    # Write model output before any of the following references are computed.
    validations=[]
    for lab,i,t in trials():
        x=q+i*m[0]+t*m[1] if lab=='mix' else q+t*sets[lab][1][i]
        row=dict(tag=lab,i=i,t=t,x=x.tolist(),features=design(q,x).tolist())
        row['prediction']=float(np.dot(row['features'],b))
        print(lab,i,t,round(row['prediction'],6))
        validations.append(row)
    archive=dict(basis=BASIS,q=q.tolist(),modes={k:v[1].tolist() for k,v in sets.items()},
                 frequencies={k:v[0].tolist() for k,v in sets.items()},
                 params=b.tolist(),condition=float(c),predictions=validations)
    Path('frozen.json').write_text(json.dumps(archive,indent=2)+'\n')
def test():
    archive=json.loads(Path('frozen.json').read_text())
    for row in archive['predictions']:
        r=reference(np.array(row['x']))
        print(json.dumps(dict(tag=row['tag'],i=row['i'],t=row['t'],**r)),flush=True)
if __name__=='__main__':
    import sys
    if sys.argv[2]=='fit':
        predict()
    elif sys.argv[2]=='test':
        test()
    else:
        raise ValueError('use fit or test')
