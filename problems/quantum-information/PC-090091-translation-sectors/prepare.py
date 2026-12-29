"""Build the pinned proof pair and the standalone short-support search."""
from pathlib import Path
import sys, os, subprocess
if not __debug__:
    raise RuntimeError("run Python without -O")
here=Path(__file__).resolve().parent
deps=Path(sys.argv[1]).resolve()
out=Path.cwd()
sys.path.insert(0,str(deps))
import replay40
replay40.prepare(deps,out)
for new,old in [('p40','produce'),('r40','reader')]:
    (out/old).replace(out/new)
subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-march=native',
                str(here/'minimal.cc'),'-o',str(out/'minimal')],check=True)
print('source sha256',replay40.FINAL)
