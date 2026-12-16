"""Select the shortest qualifying schedule per tier from saved search runs."""
import sys,json
from pathlib import Path
from shoot import Pulse, get

choices = {}
for n,spec in enumerate(json.loads(Path("task/instances.json").read_text())["tiers"],1):
    p = Pulse(spec)
    best = float("inf")
    for file in sorted(Path(".").glob("*.json")):
        if not file.name.startswith(("run","best")):continue
        v=json.loads(file.read_text())
        if len(v['dt']) != [0,24,36,48][n]:continue
        u=get({"tiers":{p.id:v}},p.id)
        t=sum(v["dt"])
        if t >= best:continue
        fn=p.residual(u,jac=False)
        fr=sum(p.residual(u,1+q*p.eps,False) for q in [-1,1])/2 if p.eps else fn
        if fn<p.tol and fr<p.rob:
            best=t
            record=(file.name, t, 1-fn, 1-fr)
            choices[p.id]=v
    print(n,record,flush=True)
if len(choices)!=3:raise ValueError("incomplete set")
Path(sys.argv[1]).write_text(json.dumps({"benchmark":"rydberg-ghz-transfer-v1","tiers":choices},indent=2)+"\n")
