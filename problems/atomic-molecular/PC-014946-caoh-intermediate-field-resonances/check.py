from pathlib import Path
import subprocess, tempfile
from verify_all import compile_cpp
with tempfile.TemporaryDirectory() as d:
 exe=Path(d)/'cc'
 print(compile_cpp(Path('caoh_cc_solver.cpp'),exe),flush=True)
 for hf in ['0','1']:
    a=Path(d)/'fields'
    a.write_text(''.join(f"{E:.4f} 100.0000\n" for E in [0.1,15,25,35,45,55,65,75,85,100,125,150,175,190,200,225,250,300,350,400,450,500,550,600]))
    p=subprocess.run([exe,'grid2d',hf,a,'4','2','4.5','4','1.0','0.0','0.05','-1'],stdout=subprocess.PIPE,text=True,check=True)
    print('hf',hf,flush=True)
    print(p.stdout,flush=True)
