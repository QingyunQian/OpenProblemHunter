import csv,math,statistics as st
assert __debug__
data={r['city']:r for r in csv.DictReader(open('joint.csv'))}
extra=list(csv.DictReader(open('controls.csv')))
assert len(extra)==len(data)==len(set(t['city'] for t in extra))==351
for e in extra:
    r=data[e['city']]
    for k,v in e.items():
        if k!='city':r[k]=float(v)
    r['tree']=float(r['mst'])+.1*float(r['blocks'])
    r['proxy']=math.sqrt(r['area']*float(r['blocks']))+.1*float(r['blocks'])
def fit(x,y):
    a,b=st.mean(x),st.mean(y)
    slope=sum((i-a)*(j-b)for i,j in zip(x,y))/sum((i-a)**2 for i in x)
    return slope,b-slope*a
def run(out,f):
    losses=[[],[],[]]
    for d in sorted({r['district'] for r in data.values()}):
        def xy(r):return tuple(math.log(float(r[k])) for k in ('N',out,f))
        x,y,h=zip(*(xy(r) for r in data.values() if r['district']!=d))
        a,b=fit(x,y)
        c,e=fit(x,h)
        q=fit([u-c*t-e for t,u in zip(x,h)],[v-a*t-b for t,v in zip(x,y)])[0]
        shift=st.mean(v-u for u,v in zip(h,y))
        for r in data.values():
            if r['district']==d:
                t,v,u=xy(r)
                for s,p in zip(losses,[a*t+b,u+shift,a*t+b+q*(u-c*t-e)]):
                    s.append((v-p)**2)
    return [math.sqrt(st.mean(t)) for t in losses]
print('model   size-only   unit-slope   fitted residual')
for out,fs in [('Y',['edges','jobs']),('miles',['tree','proxy'])]:
    for f in fs:print(f,*['%.7f'%t for t in run(out,f)])
for k,runs in enumerate(zip(*(run('Y','s'+str(i)) for i in range(24)))):
    if k:
        print('shuffle',k,'min mean max',*['%.7f'%t for t in (min(runs),st.mean(runs),max(runs))])
