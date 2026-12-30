from verify_all import KM_HC_SCAN_CPP,compile_cpp
from pathlib import Path
import tempfile,subprocess,os
with tempfile.TemporaryDirectory() as d:
    d=Path(d)
    exe=compile_cpp(d,"scan",KM_HC_SCAN_CPP)
    def scan(q,x,y,n,points):
        f=d/"grid"
        f.write_text("".join(" ".join(map(str,row))+"\n" for row in points))
        cmd=[str(exe),'--p','1','--q',str(q),'--Nx',str(x),'--Ny',str(y),'--N',str(n),'--grid',str(f),'--threads','1','--neigs','4','--hopcut','1e-4','--tol','1e-7','--lanczos','125']
        for l in subprocess.check_output(cmd,text=True,env={**os.environ,'OMP_NUM_THREADS':'1'}).splitlines():
            if l.startswith("PT "): print(l,flush=True)
    scan(2,2,5,10,[(0,0,0,0),(1,0,0,0),(0,1,0,0),(-.8,1,1,0),(0,0,0,2)])
    scan(3,2,4,8,[(-.9,1.4,1.,0)])
    scan(5,1,6,6,[(-.6,.9,.6,0)])
    scan(6,1,6,6,[(a,1,1,0) for a in (0,-.5,-.7,-.75,-.8,-.85,-.9,-1)]+[(-.8,b,b,0) for b in (.6,.8,1.2)]+[(-.8,1,.5,0),(0,0,0,0)])
