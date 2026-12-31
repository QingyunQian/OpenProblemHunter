from pathlib import Path
import os,subprocess,tempfile,sys
from verify_all import compile_cpp
from variant import driver
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
with tempfile.TemporaryDirectory() as d:
    for what in ["blocks","fingerprint","refined"]:
        exe=Path(d)/what
        print(compile_cpp(driver(what,d),exe),flush=True)
        subprocess.run([exe,"blocks" if what=="refined" else what],check=True)
    for name in ["reflection.py","check.py","alt.py"]:
        print(name,flush=True)
        subprocess.run([sys.executable,"-B",name],check=True)
