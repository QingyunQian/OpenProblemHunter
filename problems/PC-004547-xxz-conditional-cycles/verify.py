if not __debug__:
    raise SystemExit("Enable assertions")
import json,math
data=json.load(open('averages.json'))
def analyze(t,detail=False):
    d=t['delta']
    tr=next((s for k,s in enumerate(t['start'][:-2])if s>2/t['D'] and all(.7<=q<=1.3 for q in t['ramp'][k:])),None)
    c=t['0']['c']
    tm=t['times']
    s=next((x for k,x in enumerate(tm) if k+6<=len(tm) and x<2*math.pi/d and max(c[k:k+6])<math.exp(-1)),None)
    def width(a):
        f=t[a]['f']
        b=sum(f[:2])/2
        if abs(f[1]-f[0])>.5*b:return None
        return next((i*d for i in range(2,len(f)-1)if max(f[i:i+2])<b/2),None)
    val=[d/tR if (tR:=tr) else None, width('0'),width('1'),2*math.pi/s if s else None]
    return val
def fmt(x):return '-' if x is None else '%.4f'%x

from itertools import product,combinations,permutations
def check_signs():
    edges=list(combinations(range(4),2))
    def cycle(x):
        return sum(math.prod(x[tuple(sorted((p[i-1],p[i])))] for i in range(4))for p in permutations(range(4)))
    vals=[cycle(dict(zip(edges,[(i+1)*s[i] for i in range(6)])))for s in product([-1,1],repeat=6)]
    assert sum(vals)==0
    assert sum(t*t for t in vals)==64*8*cycle(dict(zip(edges,[i*i for i in range(1,7)])))
check_signs()
assert len(data)==15 and sum(t[0]['n']for t in data)==2364
for rows in sorted(data,key=lambda u:(u[0]['L'],u[0]['W'])):
    t=rows[0]
    a=analyze(t)
    if t['W']>=1.4:
        assert a==[None]*4
        continue
    # Check sensitivity to the midpoint frequency approximation.
    def crossing(sign):
        tm=t['times']
        v=[x+sign*.0005*y for x,y in zip(t['0']['c'],tm)]
        return next(j for j in range(len(v)-5)if max(v[j:j+6])<math.exp(-1))
    print(t['L'],t['W'],*[fmt(x)for x in a],crossing(-1),crossing(1))
    if t['L']==12:
        assert all(all(analyze(u))for u in rows)
        print('split ramp',*[fmt(analyze(u)[0])for u in rows[1:]])
for w,k in [(40,6),(55,4),(70,3)]:
    t=next(r for r in data if r[0]['L']==12 and r[0]['W']==w/100)
    assert all(k*u['delta']<analyze(u)[1]for u in t)
    b=json.load(open('cuts%d.json'%w))
    assert len(b)==80 and all(q==k and v>0 for d,q,z,v in b)
    x=sum(z for d,q,z,v in b)
    y=sum(v for d,q,z,v in b)
    print(w,k,fmt(x/len(b)),fmt(x/y**.5),fmt(y/x**2))
    if w==40:assert 3*y/x**2<.04
