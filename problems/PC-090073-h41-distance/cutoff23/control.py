"""Recover the weight-24 support from a complete two-half batch."""
from math import comb, prod
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Assertions required")
here = Path(__file__).resolve().parent
binary = Path(sys.argv[1] if len(sys.argv) > 1 else "./bucket").resolve()
known = (48,73,78,79,95,111,116,120,131,140,141,170,181,183,185,189,199,243,245,249,299,300,308,324)
x = '00000214'
y = '00430000'
def orbit_count(pattern):
    return prod(comb(41,int(d)) for d in pattern)//41
with TemporaryDirectory() as work:
    root=Path(work)
    (root/"columns.txt").write_bytes((here/"columns.txt").read_bytes())
    (root/"plan24.txt").write_text(f"1 4 {orbit_count(x)} {orbit_count(y)} {x} 1 {y}\n")
    p=run([binary,'24','1','4'],cwd=root,capture_output=True,text=True)
    assert p.returncode==19,(p.returncode,p.stdout,p.stderr)
    items=p.stdout.split()
    assert items[:2]==['WORD','24']
    sites=list(map(int,items[2:]))
    assert len(sites)==len(set(sites))==24 and min(sites)>=0 and max(sites)<328
    cols=[list(map(int,line.split())) for line in (root/"columns.txt").read_text().splitlines()]
    for row in range(3):
        for bit in range(41):
            assert sum(cols[q//41][row]>>((bit-q)%41)&1 for q in sites)%2==0
    shifts=[d for d in range(41) if sorted(41*(q//41)+(q+d)%41 for q in known)==sites]
    print(*items)
    print("zero syndrome, shifts relative to known support",shifts)
    assert len(shifts)==1
