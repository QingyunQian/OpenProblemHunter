import re
from pathlib import Path
t=Path('verification_output.txt').read_text()
rows=re.findall(r'x=([0-9.]+) .*?c_eff\*\(4pi\)\^4=\s*([+\-\d.]+)\+/-([\d.]+)',t)
print(rows)
a=[(float(x),float(y),float(e)) for x,y,e in rows[:8]]
assert len(a)==8
for k in [0,1,2]:
    L=max(y-k*e for x,y,e in a)
    U=min(y+k*e for x,y,e in a)
    print('k, best constant, required residual',k,(L+U)/2,max(0,(L-U)/2))
