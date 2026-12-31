from variant import driver
from pathlib import Path
from verify_all import compile_cpp
import subprocess,tempfile,os
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
with tempfile.TemporaryDirectory() as d:
    exe=Path(d)/"cc"
    print(compile_cpp(driver('reflection',d),exe),flush=True)
    print("field Lmax dlogr pol entrances dimension quench elastic inelastic short",flush=True)
    for E in [35,65,600]:
        subprocess.run([exe,"compare","2","0.05",str(E)],check=True)
