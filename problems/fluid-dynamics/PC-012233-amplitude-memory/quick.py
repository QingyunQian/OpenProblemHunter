"""Independent diagnostics from a printed NS amplitude budget."""
from pathlib import Path
from sys import argv
import numpy as np
s=Path(__file__).with_name('alternate.txt' if '--alternate' in argv else 'check.txt').read_text().strip().splitlines()
assert s[-1]=='PASS'
i0=[j for j,t in enumerate(s) if t.startswith('shell,')]+[len(s)-1]
assert len(i0)==7
for i,j in zip(i0[:-1],i0[1:]):
    print(s[i]);print(s[i+1])
    x,q,r,h,l,b,v,fd,E,F=np.loadtxt(s[i+3:j]).T
    assert max(abs(r-E-F))<2.e-5
    assert max(abs(h-l-b-v))<2.e-5
    print('peak lag, k*lag, rate/k, low p, residual, common fraction, max FD difference')
    m=np.argmax(h*(q<3))
    print(*np.round([x[m],q[m],h[m],l[m],b[m],E[m]/r[m],max(abs(fd-h))],5))
    print('first transfer zero k*t, negative minimum and low-p value, late signed integral normalized by lost H*r')
    D=np.gradient(h*r,q)
    Dl=np.gradient(l*r,q)
    y=np.where(D<0)[0][0]
    k=np.argmin(D)
    later=(q>q[m])&(q<6)
    print(*np.round([q[y],D[k],Dl[k],Dl[later].sum()/D[later].sum()],5))
    for i1,i2 in [(0,1),(2.5,4),(4,6),(6,8)]:
        z=(q>=i1)&(q<i2)
        if r[z].min()<.025:
            print(i1,i2,"fit omitted near a zero or weak covariance",min(r[z]))
            continue
        w=np.polyfit(q[z],np.log(r[z]),1)
        print(i1,i2,'mean H/k, sd, low p, residual, exp. fit rate/k, max |log error|, common fraction',
              *np.round([h[z].mean(),h[z].std(),l[z].mean(),b[z].mean(),-w[0],
                         max(abs(np.polyval(w,q[z])-np.log(r[z]))), (E[z]/r[z]).mean()],5))
print("PASS")
