"""Exercise record-failure paths without changing the original files."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import audit
from dispatch import jobs

if not __debug__:
    raise RuntimeError("Assertions required")

w=int(sys.argv[1])
spec,_=audit.schedule(Path(f'plan{w}.txt'))
rows=Path(f'records{w}.txt').read_text().splitlines()
work=jobs(w)
assert len(work)==len(rows)
for j,(line,(total,f,g,lo,hi)) in enumerate(zip(rows,work,strict=True)):
    v=list(map(int,line.split()))
    assert v[:5]==[j,f,g,lo,hi] and v[6]+v[7]==total
if w==23:
    import sample
    wanted=[rows[t[0]] for t in sample.subset(23)]
    assert len(wanted)==29 and wanted==Path('sample23.txt').read_text().splitlines()
with TemporaryDirectory() as temp:
    path=Path(temp)/'bad'
    def reject(lines):
        path.write_text('\n'.join(lines)+'\n')
        try:
            audit.records(path,spec)
        except AssertionError:
            return
        raise ValueError("Accepted a damaged transcript")
    reject(rows[1:])
    reject(rows+[rows[0]])
    for k in [3,4,5,6,7,10]:
        p=rows[0].split()
        p[k]=str(1+int(p[k]))
        reject([' '.join(p)]+rows[1:])
print('Verified shard IDs and rejected eight damaged transcripts')
