if not __debug__:
    raise SystemExit("Enable assertions")
import math,csv,statistics as st
rows=list(csv.DictReader(open("joint.csv")))
assert len(rows)==len({t['city'] for t in rows})==351
def line(x,y):
    a,b=st.mean(x),st.mean(y)
    c=sum((i-a)*(j-b)for i,j in zip(x,y))/sum((i-a)**2 for i in x)
    return c,b-c*a
def resid(x,y):
    c,d=line(x,y)
    return [j-(c*i+d) for i,j in zip(x,y)]
def calc(data):
    keys='N miles Y mst blocks edges sites c250 c1000 c2000'.split()
    x,l,y,v,h,e,w,k,m,p=zip(*[tuple(math.log(float(t[a]))for a in keys) for t in data])
    def s(u):return line(x,u)[0]
    def test(u,z):
        rz=resid(x,z)
        ru=resid(x,u)
        return [s(u),line(ru,rz)[0],st.correlation(ru,rz),s(z)-s(u)]
    print('slopes N: roads jobs homes tree worksites mean degree',*[round(s(z),5)for z in [l,y,h,v,w,[i-j for i,j in zip(e,w)]]])
    for d in [0,.05,.1,.2]:
        t=[math.log(math.exp(i)+d*math.exp(j))for i,j in zip(v,h)]
        print('tree+',d,*[round(i,5)for i in test(t,l)])
    print('edges',*[round(i,5)for i in test(e,y)])
    for c in (k,m,p):
        a,b,r,_=test([i+j for i,j in zip(x,c)],y)
        print('neighborhood',*[round(i,5)for i in [a,b,r,1+b*a]])
for cut in [0,1000,10000]:
    calc([t for t in rows if float(t['N'])>=cut])
for resp in ('miles','Y'):
    def xy(t):
        g=lambda k:float(t[k])
        u=g('mst')+.1*g('blocks') if resp=='miles' else g('edges')
        return math.log(g('N')),math.log(g(resp)),math.log(u)
    se=[]
    for d in sorted({t['district'] for t in rows}):
        x,y,u=zip(*[xy(t)for t in rows if t['district']!=d])
        a,b=line(x,y)
        gap=st.mean(j-i for i,j in zip(u,y))
        for t in rows:
            if t['district']==d:
                i,j,h=xy(t)
                se.append(((a*i+b-j)**2,(h+gap-j)**2))
    print(resp,'LODO RMSE',*[round(st.mean(i)**.5,6) for i in zip(*se)])
