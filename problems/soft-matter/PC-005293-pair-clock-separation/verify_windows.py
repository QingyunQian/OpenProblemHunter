"""Audit all rows and the quantitative window comparisons in the manuscript."""
from decimal import Decimal as D, getcontext
import re, subprocess, sys
from pathlib import Path

getcontext().prec=45
out=subprocess.check_output([sys.executable,"windows.py"],text=True).strip()
assert out==Path("check_output.txt").read_text().split("\npython3 windows.py\n")[-1].strip()
rows=iter(out.splitlines())
for name,c,d,bounds in [('Al',645,680,'1 69'),('BLJ',491,502,'-20 42'),('CuZr',792,900,'79 137')]:
    assert next(rows)==name+' gap range '+bounds
    for start in (10,50,100):
        a=D(d+start)
        for frac in [D('.05'),D('.15')]:
            b=a*(1+frac)
            p=((b-c).ln()-(a-c).ln())/((b-d).ln()-(a-d).ln())
            # Maximize minus the secant residual by a ternary search.
            def y(t):
                return p*((t-d).ln()-(a-d).ln())-((t-c).ln()-(a-c).ln())
            lo,hi=a,b
            for _ in range(125):
                l=(2*lo+hi)/3
                r=(lo+2*hi)/3
                if y(l)>y(r):
                    hi=r
                else:
                    lo=l
            radius=y((lo+hi)/2)/2
            def grid(m):
                return max(y(a+(b-a)*i/m) for i in range(m+1))/2
            line=next(rows)
            target=(f"{a}..{b:.2f} exponent ratio {p:.5f} log cost/nu {radius:.6f}, "
                    f"3 and 6 nodes {grid(2):.6f} {grid(5):.6f}, factor(nu=2) {(2*radius).exp():.5f}")
            assert target==line,(target,line)
assert next(rows,None) is None
paper=Path("submission/solution.md").read_text()
for phrase in ['0.087013 for Al (690 to 793.50 K) and 0.057012 for BLJ (512 to 588.80 K)',
               '5% window (512 to 537.60 K) gives 0.023154',
               '0.085523 on the continuum, 0.066327 on three equally spaced nodes and 0.084401 on six',
               '1000 K cuts the continuum number to 0.012558',
               'from 0.027814 to 0.006622','0.28632 times the initial one']:
    assert phrase in paper, phrase
print("18 window rows, 3 gap ranges and manuscript comparisons passed")
