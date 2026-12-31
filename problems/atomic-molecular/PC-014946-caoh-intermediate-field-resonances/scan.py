"""Run all |M| blocks independently, resume completed jobs in a private directory."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os, subprocess,sys
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
from verify_all import compile_cpp
out=Path('scan_runs')
out.mkdir(exist_ok=True)
exe=out/'scan'
print(compile_cpp(Path('scan.cpp'),exe),flush=True)
def calc(t):
    L,M,E=t
    f=out/f"{L}-{M}-{E}"
    if not f.exists():
        row=subprocess.check_output([exe,str(L),str(M),str(E)],text=True)
        f.write_text(row)
        print("done",*t,flush=True)
    return f.read_text()
jobs=[(L,M,E) for L in (4,6,8,10,12,14,16) for M in range(L+1) for E in (35,65,600)]
def size(job):
    L,M,E=job
    return (L-max(0,M-1)+2 if M else (L+2)/2)
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
    list(pool.map(calc,sorted(jobs,key=size,reverse=True)))
Path('scan.txt').write_text(''.join(map(calc,jobs)))
