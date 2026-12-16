"""Replay one known Z logical in the added (4,4,3) triple path.

Use a temporary instrumented copy. The control is heavier than the exclusion
cutoff. Check the exact support at the point where completed rows are weighed.
"""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from functools import reduce
from operator import xor
from runpy import run_path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
data=Path(sys.argv[1])
assert sha256(data.read_bytes()).hexdigest()=="fe41caca55364d0bf1b0315ba87ecd6b4fc4e8ede3a0b31dae78c431a9620f6d"
edges=[tuple(map(int,x.split())) for x in data.read_text().splitlines()[18+612:]]
g=run_path(str(root/"graph.py"))
hz=g["matrix"]("z")
w=sum(1<<i for i in g["WITNESS"])^hz[275]
control={i-i%17+(i+11)%17 for i in range(612) if w>>i&1}
assert len(control)==41
def column(e):
    u,v,a,b,t=e
    return (a<<(9*u))|(b<<(153+9*v))|(t<<306)
tag=reduce(xor,(column(edges[i]) for i in control))
assert not tag&((1<<306)-1) and tag>>306
free=[0,1,2,4]
assert sum(1<<i for i in free)==23
outside=[i for i in range(17) if i not in free]
q=[[j for j,e in enumerate(edges) if e[0]==u] for u in range(17)]
parts=[tuple(i for i,j in enumerate(a) if j in control) for a in q]
assert {i:len(parts[i]) for i in outside if parts[i]}=={7:4,8:4,9:4,10:3,12:4}
# Stable sorting by weight places each degree in lexicographic local order.
def index(u):
    labels=[edges[j][2] for j in q[u]]
    words=[w for d in [3,4] for w in combinations(range(36),d)
           if not reduce(xor,(labels[i] for i in w))]
    assert len(words)==228
    return 228*outside.index(u)+words.index(parts[u])
chosen=dict(zip("xyadc",map(index,[7,12,8,9,10])))
chosen_row={"r."+key:sum(1<<j for j in parts[u]) for key,u in zip(["x","y","z","last"],free)}
chosen_row.update({"weight":41,"r.tag":tag>>306})
def cond(p):
    return " && ".join(f"{k}=={v}ULL" for k,v in p.items())
cpp=(root/"nine.cpp").read_text()
def patch(a,b):
    global cpp
    assert cpp.count(a)==1
    cpp=cpp.replace(a,b)
patch("struct Stats {","bool probe=false; unsigned found=0;\nstruct Stats {")
patch("Mask f=masks[i];","Mask f=masks[i]; if(f!=23) continue;")
patch("audit(edges);","audit(edges); if(sector!='Z')continue;")
patch("st.systems==masks.size()","found==1 && st.systems==1")
line="st.test(s,rows[x]+rows[y]+rows[a]+rows[d]+rows[c],11+wt[x]+wt[y]);"
patch(line,"{probe=("+cond(chosen)+");"+line+"probe=false;}")
patch("if (weight<=bound)", "if (probe && "+cond(chosen_row)+") ++found; if (weight<=bound)")
with TemporaryDirectory() as temp:
    src=Path(temp)/"probe.cpp"
    dst=Path(temp)/"probe"
    src.write_text(cpp)
    subprocess.run([os.environ.get("CXX","g++"),"-std=c++20","-O3","-march=native",str(src),"-o",str(dst)],check=True)
    subprocess.run([str(dst),str(data)],check=True,capture_output=True)
print("PASS exact 41-edge Z control with free mask 23 and designated sources 8 and 9.")
