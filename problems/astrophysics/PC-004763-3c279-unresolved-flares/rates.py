"""Sensitivity example, not a fit of a parent rate to LAT observations."""
from math import sqrt
F=3.23e-7
for X in [1.e11,3.e11]:
    N=F*X
    print('exposure, N, singleton rate per s',X,N,150*N*9000*F)
    for rate,days in [(1,7),(1/60,60),(1/86400,30)]:
        D=rate*days*86400
        print('rate/s, days, overlap, peak, TV upper', rate,days,D,F/D,min(1.,sqrt(N/(4*D))))
