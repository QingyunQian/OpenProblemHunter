from pathlib import Path
from statistics import mean, stdev
from math import sqrt
for f in ['T6.5.txt','paired.txt','T4.0.txt','long.txt']:
 a=[[float(t) for t in l.split()] for l in Path(f).read_text().splitlines() if not l.startswith("col")]
 assert len(a)==16 and all(r[0]==i//2 and r[1]==300*(i%2) for i,r in enumerate(a))
 print(f, 'T, P, max split, minimum CM times',mean(r[2] for r in a),mean(r[3] for r in a),max(max(r[8]/r[9],r[9]/r[8]) for r in a),48/max(r[7] for r in a))
 for col in [7,10,11]:
    d=[t[col]-s[col] for s,t in zip(a[::2],a[1::2])]
    print(col,mean(d),2.365*stdev(d)/sqrt(8),min(d),max(d))
