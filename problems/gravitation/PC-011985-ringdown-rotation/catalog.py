# SPDX-License-Identifier: Apache-2.0
"""Run with two data paths to regenerate the SXS nonspinning table."""
import numpy as np
from pathlib import Path
import hashlib
import csv
import re
import sys


def rebuild(rawname, metaname):
    raw = Path(rawname).read_bytes()
    meta = Path(metaname).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="ff48fa565244ff141f1ba2c89e096866016ab78e5ad139ed64dd1b0293d0144f"
    assert hashlib.sha256(meta).hexdigest()=="95346797014fcb6e0f15c72d7ac5fb96db0df1a413a8d63bf34e4b4673d2516c"
    # Read the numeric blocks of this pinned joblib file as data.
    # Never execute pickle instructions. The first is the waveform ID
    # vector. Forty minus one amplitude arrays and then as many phases
    # follow, in the order of the keys in the authors' dictionary.
    offset = [i+1+raw[i] for i in [m.end() for m in re.finditer(rb'ub',raw)]
              if 1 <= raw[i] <= 16 and raw[i+1:i+1+raw[i]] == b'\xff'*raw[i]]
    assert len(offset)==93
    ids=np.frombuffer(raw,"<U12",394,offset[0])
    def vec(i):
        return np.frombuffer(raw,"<f8",394,offset[i])
    # Compare a separate mode with the published data-reading notebook.
    np.testing.assert_allclose(vec(5)[:4], [1.65043346e-05,1.65079495e-05,
                                             1.89956413e-02,1.93701060e-02])
    np.testing.assert_allclose(vec(44)[:4], [4.21937387,4.21858389,6.28318531,2.04399969])
    data = {x['waveform_id']: x for x in csv.DictReader(meta.decode().splitlines())}
    table = []
    for j,k in enumerate(ids):
        x=data[k]
        if max(abs(float(x[q])) for q in ['spin1','spin2'])>=.001:
            continue
        table.append([int(k[-4:]),float(x['mass_ratio']),
                      *[vec(i)[j] for i in [1,7,11,40,46,50]]])
    table.sort(key=lambda r:r[1])
    return np.array(table)


if len(sys.argv)==3:
    tab=rebuild(*sys.argv[1:])
    np.savetxt('sxs.dat',tab,fmt='%.12g',
               header='SXSindex q |220| |320| |440| phi220 phi320 phi440; postmerger 3dq8_20M')
else:
    tab=np.loadtxt(Path(__file__).with_name("sxs.dat"))
k,q,b,c,g,v,w,z = tab.T
for mode,mag,phi in [(32,c/b,w-v),(44,g/b,z-2*v)]:
    print("mode",mode)
    for i in range(len(q)):
        print(int(k[i]),round(q[i],4),round(mag[i],5),round(np.angle(np.exp(1j*phi[i])),5))

    print('q range, count, median magnitude ratio and median principal relative phase')
    for r,s in [(1.18,1.55),(1.8,2.01),(2.25,2.55),(2.97,3.04)]:
        i=(q>=r)&(q<=s)
        value=np.angle(np.exp(1j*phi[i]))
        print(r,s,i.sum(),round(np.median(mag[i]),5),round(np.median(value),5))
