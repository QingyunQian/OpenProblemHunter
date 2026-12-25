def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from cmath import exp,pi
from random import Random
from collections import defaultdict
rng=Random(4576)
r=range(8)
def mat(f):return [[f(i,j) for j in r] for i in r]
def cay(V):
    a=[[int(i==j)+s*1j*V[i][j] for s in [1,-1] for j in r] for i in r]
    for i in r:
        a[i]=[x/a[i][i] for x in a[i]]
        for j in r:
            if j!=i:a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[8:] for row in a]
for name,C,T in [('AIII',0,0),('D',1,0),('C',-1,0),('BDI',1,1),('DIII',1,-1),('CI',-1,1),('CII',-1,-1)]:
    W=mat(lambda i,j:complex(rng.random()-.5,rng.random()-.5))
    V=mat(lambda i,j:W[i][j]+W[j][i].conjugate())
    for bit,s,anti,par in [(1,C,C!=0,-1)]+([(2 if T<0 else 0,T,True,1)] if T else []):
        def tr(i,j):
            x=V[i^bit][j^bit]
            return (-1 if s<0 and (i^j)&bit else 1)*(x.conjugate() if anti else x)
        V=mat(lambda i,j:(V[i][j]+par*tr(i,j))/2)
    M=cay(V)
    d=2 if T<0 else 4
    z=[[(-1)**(i%2)*int(i//(8//d)==k) for k in range(d)] for i in r]
    A=defaultdict(complex)
    for i,j in product(r,repeat=2):
        A[tuple(x+y for x,y in zip(z[i],z[j]))]+=M[i][j]*M[j][i]
    traces=[]
    for theta in product(range(5),repeat=d):
        E=[exp(2j*pi*sum(a*b for a,b in zip(theta,u))/5) for u in z]
        traces.append(sum(M[i][j]*M[j][i]*E[i]*E[j] for i,j in product(r,repeat=2)))
    F=sum(abs(x)**2 for x in A.values())
    check(abs(F-sum(abs(t)**2 for t in traces)/len(traces))<1e-10)
    check(abs(A[(0,)*d]-sum(traces)/len(traces))<1e-10)
    print(name,'raw %.7f connected %.7f'%(F,F-abs(A[(0,)*d])**2))

# Exact signed class-D traces, integer amplitudes before the m**(-t/2) factor.
from fractions import Fraction as Q
def form(a,b,l):
    f=a&b&1
    for j in range(l):
        x,y=a>>(1+2*j),b>>(1+2*j)
        f^=((x&1)*((y&1)^(y>>1&1)))^((x>>1&1)*(y>>1&1))
    return 1-2*f
for l,tmax in [(1,5),(2,3)]:
    m=2**(2*l+1)
    matD=[[form(a,b,l) for b in range(m)] for a in range(m)]
    for a,b in product(range(m),repeat=2):
        check(sum(x*y for x,y in zip(matD[a],matD[b]))==m*(a==b))
    for t in range(1,tmax+1):
        amplitudes=defaultdict(int)
        for word in product(range(m),repeat=t):
            # Fix the first incoming sign. Its opposite conjugates the character.
            p=0
            q=[]
            value=1
            for j,a in enumerate(word):
                p^=a&1
                q.append((-1 if p else 1)*(a+1))
                value*=matD[a][word[j-1]]
            if p:continue
            key=tuple(sorted(q))
            # Cancel opposite visits, retaining the multiplicity of the rest.
            red=list(key)
            for x in key:
                if x>0 and -x in red:
                    red.remove(x)
                    red.remove(-x)
            amplitudes[tuple(red)]+=value
            amplitudes[tuple(-x for x in reversed(red))]+=value
        raw=Q(sum(x*x for x in amplitudes.values()),m**t)
        disc=Q(amplitudes[()]**2,m**t)
        if t==1:check(raw==1)
        if t==2:check(disc==1)
        print("D orbit labels",m,"time",t,"raw",raw,"connected",raw-disc)
# Check the binary cancellation for every nonzero adjacency on two labels.
for mask in range(1,16):
    def bil(x,y):
        return sum(x[a]*y[b]*((mask>>(2*a+b))&1) for a,b in product(range(2),repeat=2))
    vec=list(product((0,1),repeat=2))
    check(abs(sum((-1)**(bil(x,x)+bil(x,y)+bil(y,y)) for x,y in product(vec,repeat=2)))<=8)
print("binary cancellation checks passed")

def pairings(left):
    if not left:
        yield ()
        return
    for j in range(1,len(left)):
        for rest in pairings(left[1:j]+left[j+1:]):
            yield ((left[0],left[j]),)+rest
for t in range(1,7):
    for ncycles in (1,2):
        k=ncycles*t
        fixed=0
        mass=Q(0)
        for pairs in pairings(tuple(range(k))):
            block={u:b for b,pair in enumerate(pairs) for u in pair}
            nxt=lambda i:i-i%t+(i+1)%t
            if any(block[nxt(i)]!=block[nxt(j)] for i,j in pairs):continue
            fixed+=1
            good=0
            for bits in product((0,1),repeat=k//2):
                for roots in product((0,1),repeat=ncycles):
                    seq=[]
                    closed=True
                    for c,start in enumerate(roots):
                        p=start
                        for j in range(c*t,(c+1)*t):
                            p^=bits[block[j]]
                            seq.append(p)
                        closed=closed and p==start
                    if closed and all(seq[i]!=seq[j] for i,j in pairs):good+=1
            mass+=Q(good,2**(k//2))
        check(mass==fixed==((t%2==0)+(ncycles==2)*t))
print('one- and two-contour leading pairings passed for times 1 through 6')
