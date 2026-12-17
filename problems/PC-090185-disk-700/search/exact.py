from math import isqrt
from fractions import Fraction as F
from pathlib import Path
from sys import argv

def rounded(file):
    coords = []
    for line in Path(file).read_text().splitlines():
        x,y = [F(t) for t in line.split()]
        # Move inside the disk before fixed-point rounding.
        scale = 10**20
        a,b = [round(v*(scale-20000)) for v in (x,y)]
        if a*a+b*b>scale*scale:
            raise ArithmeticError("outside")
        coords.append((a,b))
    def decimal(x,d):
        y=str(abs(x)).zfill(d+1)
        return ("-" if x<0 else "")+y[:-d]+"."+y[-d:]
    def output():
        return "".join(decimal(a,20)+" "+decimal(b,20)+"\n" for a,b in coords)
    n=len(coords)
    Path("n%d.txt"%n).write_text(output())
    total=0
    for i,(x,y) in enumerate(coords):
        for u,v in coords[:i]:
            total += isqrt((10**44*scale**2)//((x-u)**2+(y-v)**2))
    print(n,"all coordinates in disk, energy",decimal(total,22),decimal(total+n*(n-1)//2,22))

for f in argv[1:]:
    rounded(f)
