# SPDX-License-Identifier: Apache-2.0
import check as c
import numpy as np
for g,weak,shell in [(c.yield1,True,False),(.06,False,True),(.08,False,True),(.10,False,True),(c.yield2,False,True),(c.yield2,False,False)]:
    u,t,p,grad,h=c.bonds(g,weak,shell)
    d=c.move(g)
    stress=grad.T@d/c.vol
    torque=-np.cross(d,grad).sum(axis=0)/c.vol
    print('strain',g,'stress',stress,'applied torque per volume',torque)
    assert np.allclose(torque,[stress[1,2]-stress[2,1],stress[2,0]-stress[0,2],stress[0,1]-stress[1,0]])
    if shell:
        assert np.allclose(torque,-np.cross(c.rest,grad).sum(axis=0)/c.vol)
