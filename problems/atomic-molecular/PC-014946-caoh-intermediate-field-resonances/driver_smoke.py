from pathlib import Path
from verify_all import compile_cpp
from variant import driver
import tempfile,subprocess,os
with tempfile.TemporaryDirectory() as d:
    for typ in ['blocks','refined','fingerprint','reflection']:
        src=driver(typ,d)
        print(typ,compile_cpp(src,Path(d)/typ),flush=True)
    c=Path(d)/'cc'
    print(compile_cpp(Path('caoh_cc_solver.cpp'),c),flush=True)
    p=Path(d)/'fields'
    p.write_text("35 100\n")
    result=subprocess.check_output([c,"grid2d","0",p,"4","2","4.5","4","1","0","0.05","-1"],text=True,stderr=subprocess.PIPE)
    row=[l for l in result.splitlines() if l and l[0].isdigit()][0]
    print("reduced 35",row.split()[2])
    assert abs(float(row.split()[2])/6.199559e-10-1)<1.e-5
