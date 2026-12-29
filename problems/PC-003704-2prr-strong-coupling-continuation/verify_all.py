from math import exp,cosh,sinh,sqrt
from pathlib import Path
import re
vals=[list(map(float,re.findall('rel=([0-9.e+-]+)',l))) for l in Path('heine.txt').read_text().splitlines()]
assert len(vals)==6 and vals[0][0]==.00827 and vals[1][0]==.0166
for name,z in zip(['elastic','inelastic'],zip(*vals)):
    print(name,min(z),max(z))
a0=1.
d=1-exp(-2*a0)
for a in [1.,1.3,2.,10.,30.]:
    for b in [1.,2.,20.]:
        for u in [.001,.05,.3,1.,2.,10.]:
            X=a+b+u
            K=sinh(a)*sinh(b)/sqrt((cosh(X)-cosh(a+b))*(cosh(X)-cosh(a-b)))
            h=exp(-u)/sqrt(1-exp(-u))
            assert .5*d**2-1e-9<K/h<.5/d**1.5+1e-9
print('Rapidity kernel sample bounds passed.')
