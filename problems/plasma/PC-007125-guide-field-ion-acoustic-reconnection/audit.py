from math import sqrt
for tag,beta,amp in [('PSP',.1,.05),('corona',.01,.05),('1AU',1.,.05)]:
    r=sqrt(1836*beta/40)
    print(tag,'rho_i/de, 3de/rho_i, heating scale',r,3/r,(3*amp/r)**2)
from pathlib import Path
assert 'push_species(ions, +1.0, mi_me, 0.0)' in Path("verify_all.py").read_text()
assert 5/25 == 1/sqrt(25)
print("required ion frequency in electron plasma units",5/25)
