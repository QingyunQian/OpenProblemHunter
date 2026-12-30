from pathlib import Path
import re
s=Path('verification_output.txt').read_text().split('--- CHECK 5:')[1].split('[PASS]')[0]
for sect in s.split('K1=')[1:]:
    a=re.findall(r'raw=([\d.]+)x .*?react=([\d.]+)x',sect)
    assert len(a)==4
    print(sect[:6],min(float(x) for x,y in a),max(float(x) for x,y in a))
# Full enumeration of circular sample records with marked source 0 and sink 3.
from itertools import product
for path in product(range(4),repeat=7):
    if 0 not in path or 3 not in path:continue
    last=[next(path[(i-j)%7] for j in range(7) if path[(i-j)%7] in (0,3)) for i in range(7)]
    count=lambda x:sum(a and not b for a,b in zip(x,x[1:]+x[:1]))
    n=count([k==0 for k in last])
    for c in [1,2,3]:
        assert count([k<c for k in path])>=n
print('length seven circular tests passed')
