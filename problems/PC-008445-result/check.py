def check(value):
    if not value: raise ArithmeticError("test failed")

from math import pi,exp
z=sum(1/k**3 for k in range(1,20000))
def radial(n):
    return sum(((j+.5)/n)**2/(exp((j+.5)/n)+1) for j in range(40*n))/n
r=.5
v=radial(2048)*r*((1-r)**-2-(1+r)**-2)/(4*pi)
check(abs(v-2*z/(3*pi))<1e-8)
print('thermal coefficient %.8f'%v)
for k in (1,3,5,7):
    a=.5**k
    for j in range(1,k+1):a/=j
    b=a
    for j in range(1,12):
        a*=-.25/(j*(k+j))
        b+=a
    print(k,'leading peak current %.9g'%(-2*b*.45826713))

import subprocess, tempfile
from pathlib import Path
with tempfile.TemporaryDirectory() as td:
    exe=str(Path(td)/"pulse")
    subprocess.run(["g++","-std=c++17","-O2","pulse.cpp","-o",exe],check=True)
    rows=subprocess.check_output([exe],text=True).splitlines()
    print("\n".join(rows))
    data={(float(t),int(l)):(float(x),float(y),float(q))
          for t,l,x,y,q in (line.split() for line in rows[1:])}
    check(len(data)==21)
    check(abs(data[0.,1][0]-2*v*sum((-1)**k*.5**(2*k+1)/(__import__('math').factorial(k)*__import__('math').factorial(k+1)) for k in range(12)))<1e-7)
    for l,cutoff in [(1,.015),(3,.01),(5,0.)]:
        for (t,harm),(_,_,ratio) in data.items():
            if l==harm:check((ratio<.1)==(t<=cutoff))
