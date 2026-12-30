from math import sqrt
import random,statistics
for d in (1.11,1.24):
    for t in (1.2,1.42):
        print(d,t,2+d*(2-t)/(2-d))
rng=random.Random(15217)
def corr(x,y):
    a,b=statistics.mean(x),statistics.mean(y)
    return sum((s-a)*(t-b) for s,t in zip(x,y))/sqrt(sum((s-a)**2 for s in x)*sum((t-b)**2 for t in y))
for q in (.8,1.,1.2):
    x=[rng.gauss(0,1) for _ in range(50000)]
    y=[rng.gauss(0,q) for _ in x]
    z=[s-t for s,t in zip(x,y)]
    print(q,corr(x,z),1/sqrt(1+q*q),corr(x,y))
