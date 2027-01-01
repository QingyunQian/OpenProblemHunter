"""First crossing of mean echo magnitude and individual crossings. Standard library."""
from math import exp,log
from statistics import mean,stdev
from collections import defaultdict
from pathlib import Path
import sys
def run():
    groups=defaultdict(list)
    p=Path(__file__).parent
    for row in (p/"traces.txt").read_text().splitlines():
        s,theta,r,*a=row.split()
        groups[int(theta),int(r)].append(list(map(float,a)))
    t=[0.]+[25.*(18000./25)**(k/24.) for k in range(25)]
    def first(A):
        for i in range(1,len(t)):
            a,b=map(lambda z:log(max(z,1.e-12)),A[i-1:i+1])
            if b<=-1<=a:return (t[i-1]+(-1-a)/(b-a)*(t[i]-t[i-1]))/1000
        return None
    for key,vals in sorted(groups.items()):
        assert len(vals)==8 and all(len(a)==len(t) for a in vals)
        avg=first(list(map(mean,zip(*vals))))
        y=[first(row) for row in vals]
        finite=[x for x in y if x is not None]
        print("angle, radius",key,"mean-curve T2 ms",round(avg,5) if avg else "censored")
        print("individual ms",*[round(x,4) if x else ">18" for x in y])
        if len(finite)==8:print("mean and SD of individual crossings",round(mean(finite),4),round(stdev(finite),4))
    print((p/"rates.txt").read_text())
if __name__=="__main__":run()
