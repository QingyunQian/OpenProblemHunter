from math import sqrt
from pathlib import Path
from hashlib import sha256
import sys
# Fig. 3 graphic as retrieved. Manual row centres, tolerance two pixels.
assert sha256(Path(sys.argv[1]).read_bytes()).hexdigest()=='e0f2bdc1becd2c2455011e8fe17ed5dbcea3e7cd25c9cce55b69cc3845a2780b'
d0,alpha,beta=6.1752,14.2155,.13598
cross=sqrt(4*alpha*beta*d0*d0/(alpha*alpha-d0*d0))
print('critical F, centre',cross,d0/alpha)
for v,y in [(.15,124),(.20,99),(.27,74),(.35,69),(.4,63),(.5,48),(.75,27)]:
    # unknown voltage calibration cancels for a constant transduction
    data=.10/v*10**((159-y)/225)
    print('drive, row, normalized amplitude, 4 pixel extremes',v,y,data,data/10**(4/225),data*10**(4/225))
    for q in (1,sqrt(2)):
        f=v*3.35*q
        A=f/(2*alpha)
        R=sqrt(A*A+beta/alpha)
        print('scale, F, predicted R/R0, apex, fraction',q,f,2*d0*R/f,A+R,d0*(A+R)/f)
