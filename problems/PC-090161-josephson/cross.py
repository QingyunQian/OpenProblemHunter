"""Second check. Direct half-plane residues and Arb Taylor enclosures."""
from flint import arb as B, arb_series, ctx
from pathlib import Path

ctx.prec=128
ctx.cap=4
C=B(108543)*2/300000
zero=B(0)
rows=[]
for line in Path(__file__).with_name('weights.txt').read_text().splitlines()[1:]:
    h,ns,ks,q,t,m,s=[w.strip() for w in line.split('|')]
    h=int(h)
    ns=list(map(int,ns.split()))
    ks=list(map(B,ks.split()))
    q,t,m,s=map(B,(q,t,m,s))
    product=B(1)
    for j in ns:
        product*=B(j-h)/(j+h)
    b=product*(1+t**2/(1-q**2))
    den=zero
    for j,k in zip(ns,ks):
        p=product*4*h*j/(j*j-h*h)
        p*=((j+h-(q+t)*(j-h))/(j+h-q*(j-h)))**2
        for r in ns:
            if j!=r:
                p*=B(r+j)/(r-j)
        den+=p**2/k
    rows.append((h,list(zip(ns,ks)),b,den,m,s))

def funcs(z):
    u=(1-z*z)/(1+z*z)
    T=u*u
    return T*(T-C), 2*u*(1-T)*(2*T-C)

def large():
    variation=[abs(v[1]) for v in funcs(arb_series([1,1]))]
    for i in range(1024):
        z=arb_series([B(2*i+1,1)/2048,1])
        for j,p in enumerate(funcs(z)):
            variation[j]+=abs(p[2])/512
    I=(32-9*B.pi())/12-C*(2-B.pi()/2)
    budget=sum(len(samples)*m*s for h,samples,b,d,m,s in rows)
    for N in range(151,1102,50):
        if I<0 and all(I*N/2+v/(4*N)+budget<0 for v in variation):
            print('Tail from',N,'variation bounds',*[v.upper().str(8) for v in variation])
            return N
    raise ArithmeticError('tail')

def eval_pair(a,r):
    inv=1/a
    f=0
    g=0
    for j in range(1,r+1,2):
        p,d=funcs(j*inv)
        f+=p
        if j>=3:
            g+=d
    return f,g

def verify(r,L,R):
    mid=(L+R)/2
    dx=B(0,(R-L)/2)
    a=mid+dx
    approx=eval_pair(arb_series([mid,1]),r)
    outer=eval_pair(arb_series([a,1]),r)
    f,g=[p[0]+dx*(p[1]+dx*u[2]) for p,u in zip(approx,outer)]
    for h,samples,b,den,m,s in rows:
        u=zero.max((a-h)/(a+h)-b)
        f-=s*m.min(u*u/den)
        for j,k in samples:
            if j>r:
                continue
            v=1-2*j*j/(a*a+j*j)
            price=k*v*v
            f+=s*m.min(price)
            if not price>m:
                g+=s*zero.max(2*k*v*(1-v*v))
    return f<0 and (R<=6 or g<0)

if __name__=='__main__':
    end=large()
    count=0
    for r in range(3,end,2):
        task=[(B(r),B(r+2))]
        while task:
            x,y=task.pop()
            if verify(r,x,y):
                count+=1
                continue
            if y-x<B('1e-8'):
                raise ArithmeticError('unresolved',x,y)
            z=(x+y)/2
            task.extend([(x,z),(z,y)])
    print('PASS: scalar signs on',count,'Arb intervals plus tail')
