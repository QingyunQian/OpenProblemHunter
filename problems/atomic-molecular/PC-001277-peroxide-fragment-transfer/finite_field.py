"""Response check by adding a weak field before solving the four-component SCF."""
import numpy as np
from fragment import make,load,weak,scf
from pathlib import Path
import json

def field(q):
    m=make(q)
    a=sum(weak(m,i,5) for i in range(m.natm))
    z=np.zeros_like(a)
    w=np.block([[z,a],[a.conj().T,z]])
    factor=1e10
    def energy(s):
        mf=scf.DHF(m)
        mf.with_ssss=True
        mf.conv_tol=2e-14
        mf.conv_tol_grad=2e-10
        mf.direct_scf_tol=1.e-16
        mf.max_cycle=120
        h=mf.get_hcore()+s*factor*w
        mf.get_hcore=lambda *args:h
        mf.kernel()
        assert mf.converged
        print('field sign',s,'energy',mf.e_tot,flush=True)
        return mf.e_tot
    return (energy(1)-energy(-1))/(2*factor)*1.e21

if __name__=='__main__':
    q=np.array(json.loads(Path('frozen.json').read_text())['q'])
    result=field(q)
    print('central estimate',result)
    target=next(y['pv'] for y in map(json.loads,Path('pilot1.log').read_text().splitlines())
                if y['step']==0 and y['check']=='base')
    print('expectation',target,'difference',result-target)
    assert abs(result-target)<.2
    print('PASS')
