"""Exact verification of the piecewise-affine dual bound outside the local cube."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path


K=2**16
D=10**10
H=21789553*(D//10**6)
Z=(0,0,0,0,0)
pairs=[(i,j) for i,j in combinations(range(5),2) if j>=2]
grid=[list(product(*[(-1,0,1) if 3+k//2 in ij else (-1,1) for k in range(4)])) for ij in pairs]
def need(ok,*msg):
    if not ok:raise ArithmeticError(*msg)

def forms(lo,hi):
    out=[((0,0,0,0,0),(-K,0,0,0,0)),(Z,(K,0,0,0,0)),((5*K,0,0,0,0),Z)]
    f=[]
    for k,(a,b) in enumerate(zip(lo,hi)):
        need((a+b)%2==0,'grid precision')
        q=[(a+b)//2,0,0,0,0]
        q[1+k]=(b-a)//2
        f.append(tuple(q))
    return out+[f[:2],f[2:]]

def minus(x,y):
    return tuple(a-b for a,b in zip(x,y))

def ev(c,i,j,k,l):
    return c[0]+c[1]*i+c[2]*j+c[3]*k+c[4]*l

def field(loc,coeffs,omit):
    need(len(coeffs)==25,'coefficient count')
    U=[(Z,Z),(Z,Z),(coeffs[:5],(H,0,0,0,0)),
       (coeffs[5:10],coeffs[10:15]),(coeffs[15:20],coeffs[20:25])]
    for idx,(p,q) in enumerate(pairs):
        if (p,q)==omit or U[p]==U[q]:continue
        x,y=[minus(a,b) for a,b in zip(loc[p],loc[q])]
        u,v=[minus(a,b) for a,b in zip(U[p],U[q])]
        # At index 0 (the middle Bernstein coefficient), replace s_i^2 by -1.
        a,b,c,d=[x[i]**2+y[i]**2 for i in range(1,5)]
        e,f,g,h=[x[i]*u[i]+y[i]*v[i] for i in range(1,5)]
        for i,j,k,l in grid[idx]:
            X=ev(x,i,j,k,l)
            Y=ev(y,i,j,k,l)
            square=X*X+Y*Y-(i==0)*a-(j==0)*b-(k==0)*c-(l==0)*d
            dot=X*ev(u,i,j,k,l)+Y*ev(v,i,j,k,l)-(i==0)*e-(j==0)*f-(k==0)*g-(l==0)*h
            need(D*square>=K*abs(dot),'coefficient',p,q,i,j,k,l,D*square-K*abs(dot))

def leaf(lo,hi,data):
    loc=forms(lo,hi)
    if len(data)==0:
        for low,high,c in zip(lo,hi,(2079,-896,3576,985)):
            need(K*(c-35)<=1000*low<=1000*high<=K*(c+35),'local inclusion')
    elif len(data)==25:
        field(loc,data,None)
    else:
        need(len(data)==50,'unexpected row')
        # A-Q and B-P must intersect strictly. Check the four orientation signs.
        for x,y,u,v in product(*zip(lo,hi)):
            need(x>0 and u>0 and u*(y+K)-x*(v+K)<0 and x*(v-K)-u*(y-K)>0,'orientation')
        field(loc,data[:25],(0,4))
        field(loc,data[25:],(1,3))

def read(path):
    rows={}
    for line in path.read_text().splitlines():
        p,*c=line.split()
        need(p not in rows and set(p)<=set('01') and 1<=len(p)<=48,'path')
        rows[p]=tuple(map(int,c))
    return rows

def full(rows):
    work=[('',(0,-2*K,0,-2*K),(5*K,2*K,5*K,2*K))]
    counts=Counter()
    while work:
        p,lo,hi=work.pop()
        if lo[0]>=hi[2] or lo[1]>=0:continue
        if p in rows:
            c=rows.pop(p)
            try:leaf(lo,hi,c)
            except ArithmeticError as exc:raise ArithmeticError(p,*exc.args) from exc
            counts[len(c)//25]+=1
            continue
        need(len(p)<48,'missing leaf',p)
        k=len(p)%4
        a,b=lo[k],hi[k]
        need((a+b)%2==0,'precision')
        m=(a+b)//2
        work.append((p+'0',lo,hi[:k]+(m,)+hi[k+1:]))
        work.append((p+'1',lo[:k]+(m,)+lo[k+1:],hi))
    need(not rows,'unused rows')
    return counts

if __name__=='__main__':
    rows=read(Path(__file__).with_name('cover.txt'))
    print('leaves',len(rows),'max depth',max(map(len,rows)))
    counts=full(rows)
    print('unconditional',counts[1],'crossing split',counts[2],'local',counts[0])
    print('PASS: outside the local cube, V >= 43.579106')
