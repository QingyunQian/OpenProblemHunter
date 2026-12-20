from verify import check_candidate_json,hashing_rate
from tempfile import TemporaryDirectory
from pathlib import Path
import json
with TemporaryDirectory() as tmp:
    p=Path(tmp)/"table.json"
    for bad in [[(3,.20,.40),(3,.21,.42)],[(5,.03,hashing_rate(5,.03)+.001)],[(3,.2,float("nan"))],[(5,.03,hashing_rate(5,.03))]]:
        p.write_text(json.dumps(dict(points=[dict(d=d,p=x,Q=q) for d,x,q in bad])))
        a=check_candidate_json(p)
        print(bad,a)
        assert a["valid"]==(bad==[(5,.03,hashing_rate(5,.03))])
