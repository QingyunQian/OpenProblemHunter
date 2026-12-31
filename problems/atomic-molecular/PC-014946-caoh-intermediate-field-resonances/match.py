"""Extra radial sensitivity check on M=0 at the published angular cutoff."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,subprocess,tempfile
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
from verify_all import compile_cpp
with tempfile.TemporaryDirectory() as t:
    src=Path(t)/'control.cpp'
    exe=Path(t)/'control'
    code=Path('scan.cpp').read_text().replace('c.dlnr=.05;', 'c.dlnr=.02; c.rm=10000.;')
    assert 'c.rm=10000.;' in code
    src.write_text(code.replace('"caoh_cc_solver.cpp"','"'+str(Path("caoh_cc_solver.cpp").resolve())+'"'))
    print(compile_cpp(src,exe),flush=True)
    def worker(field):
        s=subprocess.check_output([exe,'16','0',str(field)],text=True)
        print(s,flush=True,end='')
        return s
    with ThreadPoolExecutor(3) as pool:
        Path('match.txt').write_text(''.join(pool.map(worker,[35,65,600])))
