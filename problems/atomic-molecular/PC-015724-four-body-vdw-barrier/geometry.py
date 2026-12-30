from pathlib import Path
import re,math
from scipy.special import beta,betainc
for A in [3,4]:
    m=A*(A-1)/2
    b=1.5*(A-2)
    c=m*2/(3*beta(1.5,b))
    assert abs(c-(16/math.pi if A==3 else 105/4))<1e-12
    for eps in (.1,.05,.025):
        t=m*betainc(1.5,b,eps**2)
        print(A,eps,c,(t/c/eps**3-1)/eps**2,-.6*(b-1))
t=Path('verification_output.txt').read_text().split('[Test 4]')[1]
for l in t.splitlines():
    if '3.0:(U=' in l:
        a=re.findall(r'([\d.]+):\(U=([+\-\d.]+),-Q=([+\-\d.]+),W=([+\-\d.]+)\)',l)
        for r,u,q,w in a:assert abs(float(u)+float(q)-float(w))<.016
        print(l.split(':')[0],[float(w) for r,u,q,w in a if float(r)>=2.6])
