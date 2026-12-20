if not __debug__:
    raise SystemExit("Enable assertions")
import csv, math, statistics as s, random
rows = list(csv.DictReader(open('cities.csv', encoding='utf-8')))
assert len(rows) == len({row['id'] for row in rows}) == 351
assert sum(int(row['O']) - int(row['I']) for row in rows) == 0
def pair(x):
    return x*(x-1)//2
def sl(x,y):
    ax,ay = s.mean(x), s.mean(y)
    return sum((a-ax)*(b-ay) for a,b in zip(x,y))/sum((a-ax)**2 for a in x)
def stats(sample):
    x,c,h,w,y = zip(*sample)
    a,b,d,e = [sl(x,v) for v in (c,h,w,y)]
    err = lambda t:s.mean([(i+j-k)**2 for i,j,k in zip(c,t,y)])**.5
    return a,b,d,a+b,a+d,e,err(h),err(w)
print('cut n exclusions C Hpair Wpair beta0 beta1 betaObs RMSE0 RMSE1')
for cut in [10000,5000,20000]:
    r,miss = [],[]
    for row in rows:
        n,h,o,i,p,y = [int(row[k]) for k in 'NHOIPY']
        if n<cut: continue
        if min(p,y,pair(h-o),pair(h-o+i))<1:
            miss.append(row['NAME'])
            continue
        r.append(tuple(map(math.log,(n,p/pair(h-o),pair(h),pair(h-o+i),y))))
    print(cut,len(r),miss,*['%.6f'%v for v in stats(r)])
    if cut==10000:
        rng = random.Random(2187)
        boot=[]
        for _ in range(2000):
            a,b,d,f,g,y,u,v=stats(rng.choices(r,k=len(r)))
            boot.append((g-f,g-y,f-y,v-u))
        for name,col in zip(['flow-change','connected-error','isolated-error','RMSE-change'],zip(*boot)):
            print(name,*['%.6f'%sorted(col)[j] for j in (49,1949)])
        print('without largest',*['%.6f'%v for v in stats(sorted(r)[:-1])])
