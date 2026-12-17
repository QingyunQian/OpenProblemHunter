"""Compare each archived server progress log with its numerical results."""
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")

here=Path(__file__).resolve().parent
for w in (21,22,23):
    rows=[list(map(int,s.split())) for s in (here.parent/f'records{w}.txt').read_text().splitlines()]
    for side,name in enumerate(('even','odd')):
        lines=(here/f'{w}-{name}.txt').read_text().splitlines()
        if w==23:
            assert lines.pop()==f'Finished {side}'
        expected=rows[side::2]
        assert list(map(int,lines[0].split()))==[w,len(expected),sum(r[6]+r[7] for r in expected)]
        ids=set()
        for line in lines[1:]:
            *nums,elapsed=line.split()
            assert float(elapsed)>0
            tag,*data=map(int,nums)
            assert tag%2==side and tag not in ids
            rec=rows[tag]
            assert tag==rec[0] and data==rec[1:5]+[rec[6]+rec[7]]
            ids.add(tag)
        assert ids==set(range(side,len(rows),2))
    print('Verified both progress logs at cutoff',w,'with',len(rows),'shards')
