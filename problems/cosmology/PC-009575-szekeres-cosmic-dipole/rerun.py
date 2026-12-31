from pathlib import Path
import subprocess,os,tempfile
env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"}
with tempfile.TemporaryDirectory() as d:
    e=d+'/observe'
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp','observer.cpp','-o',e],check=True)
    for cmd,f in [([e],'fit.txt'),([e,'-93.066'],'cone.txt')]:
        s=subprocess.check_output(cmd,env=env,text=True)
        print(s)
        Path(f).write_text(s)
    print(subprocess.check_output(['python3','-B','fit.py'],env=env,text=True),end="")
