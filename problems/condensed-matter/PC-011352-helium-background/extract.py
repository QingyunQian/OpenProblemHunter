import sys,hashlib,zipfile
from pathlib import Path
import numpy as np
p=Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='148f4f16fe43460cc36e46cf03b81ea75d02893f13570b04a8eaf7e4d89d996c'
with zipfile.ZipFile(p) as z:
    with z.open("data/epaps_raw/bin_Cp_040803.TXT") as f:
        dt,c,s=np.loadtxt(f,skiprows=1).T
assert (dt>0).sum()==19 and min(s)>0
for label,j in [('normal',dt>0),('cold',dt<0)]:
    print(label,sum(j),min(abs(dt[j]))/2.1768,max(abs(dt[j]))/2.1768)
    np.savetxt(label+'.csv',np.c_[abs(dt[j])/2.1768,c[j],s[j]],delimiter=',',header="abs_t,Cp,sigma")
