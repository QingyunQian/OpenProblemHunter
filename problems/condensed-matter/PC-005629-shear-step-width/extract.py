"""Read blue diamond centers of Benhabib et al. Fig. 2b.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import hashlib,re,sys,subprocess,tempfile
import numpy as np
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9ed8ff4efbc63c330be1773d27ed84ab05e6d8a1c83c41aff643c84b52d9f8fd'
with tempfile.TemporaryDirectory() as tmp:
    svg=Path(tmp)/'page.svg'
    subprocess.run(['pdftocairo','-svg','-f','3','-l','3',str(p),str(svg)],check=True)
    out=[]
    for t in svg.read_text().splitlines():
        if 'fill="rgb(0%, 0%, 100%)"' not in t:continue
        a=t.split(' d="')[1].split(' Z')[0]
        x,y=np.array(re.findall(r'[\d.]+',a),float).reshape(4,2).mean(axis=0)
        if ' transform=' not in t:
            x=(x+11.374987)/.130848
            y=(y+36.498264)/.130849
        out.append(((x-500)/690,(1987-y)/3255))
assert len(out)==129
np.savetxt(sys.argv[2],sorted(out),fmt='%.7f',delimiter=',',header='temperature_K,difference_dv_v_ppm',comments='')
