import json,sys
from pathlib import Path
name,target=sys.argv[1:3]
b=json.load(open('dn/submission/submission.json'))
for k,site in zip(b['tiers'],[4,6,8]):
    b['tiers'][k]=json.loads(Path(name+str(site)+'.json').read_text())
Path(target).write_text(json.dumps(b,indent=2)+'\n')
print('total',sum(sum(t['dt']) for t in b['tiers'].values()))
