"""Directional finite differences of the complex terminal residual."""
import json
from pathlib import Path
import numpy as np
from shoot import Pulse, get

rng=np.random.default_rng(13)
data=json.loads(Path("submission.json").read_text())
for spec in json.loads(Path("task/instances.json").read_text())["tiers"]:
    p=Pulse(spec)
    u=get(data,p.id)
    d=rng.normal(size=u.shape)
    d=d/np.linalg.norm(d)
    for scale in ([1.,.98,1.02] if p.eps else [1.]):
        h=2e-6
        r,J=p.residual(u,scale)
        fd=(p.residual(u+h*d,scale)[0]-p.residual(u-h*d,scale)[0])/(2*h)
        err=max(abs(fd-J@d.ravel()))
        print(p.id,scale,err,flush=True)
        if not (err<1e-6):raise ArithmeticError("directional derivative")
