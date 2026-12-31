"""Generate alternate drivers from the archived solver. Compile from the problem directory."""
from pathlib import Path
import hashlib
def variant(name):
    s=Path("caoh_cc_solver.cpp").read_text()
    s=s[:s.index('    if (mode == "unit_test")')]
    if name!='blocks':
        s=s.replace("double rm = 4000.0","double rm = 10000.0")
    if name=='reflection':
        key='            int Mpair = (dm.m2_exact'
        s=s.replace(key,'            '+Path("x_channels.inc").read_text()+key)
    patch='blocks' if name=='refined' else name
    s+=Path(patch+".inc").read_text()
    if name=='refined':s=s.replace("c.dlnr=.05","c.dlnr=.02")
    return s
def digest(s):return hashlib.sha256(''.join(s.split()).encode()).hexdigest()
def driver(name,folder):
    path=Path(folder)/(name+'.cpp')
    path.write_text(variant(name))
    return path
