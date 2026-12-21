"""Small exact cross-checks. No asymptotic conclusion relies on sampling."""
from itertools import product
from collections import Counter

def injection():
    # powers of exp(i*pi/4), omitting common normalization
    for x in [0,1]:
        for s in [1,-1]:
            assert [((m+(0 if s==1 else -2)*m)%8) for m in (0,1) if x^m==0]==[s*x%8]
    for a,b,c in product(range(2),repeat=3):
        assert [4*x*y*z for x,y,z in product(range(2),repeat=3) if (x^a,y^b,z^c)==(0,0,0)]==[4*a*b*c]
    for a,b,c,d in product(range(2),repeat=4):
        assert sum((-1)**(h*c+a*b*h+h*d) for h in range(2))==2*int(d==(c^(a*b)))

def paired():
    cases=0
    for width in range(1,6):
        for A,B in product(range(1<<width),repeat=2):
            for col in range(width):
                one=1<<col
                def parity(m):return (m&one).bit_count()%2
                for r,s,t in product(range(2),repeat=3):
                    if r and s:continue
                    out=t^((parity(A)^s)&(parity(B)^r))^parity(A&B)
                    assert out==t^(r&parity(A))^(s&parity(B))
                    cases+=1
    return cases

def symp(a,b):
    return ((a&b>>1)^(b&a>>1))&0x55555555
def orth(a,b):return symp(a,b).bit_count()%2==0
def states(n):
    # unsigned stabilizer subspaces in interleaved x,z order
    vec=range(1,4**n)
    cur={frozenset({0})}
    for i in range(n):
        cur={v|frozenset(a^b for b in v) for v in cur for a in vec if a not in v and all(orth(a,b) for b in v)}
    assert len(cur)==prod_count(n)
    counts=Counter()
    for v in cur:
        ds=[]
        for j in range(n+1):
            sub=[b for b in v if b<4**j]
            d=len(sub).bit_length()-1
            assert 2**d==len(sub)
            ds.append(d)
            if j:
                r=j-1-ds[j-1]
                assert abs(j-d-r)<=1
                assert 2*(j-ds[j-1])+1==2*r+3
        counts[tuple(j-d for j,d in enumerate(ds))]+=2**n
    for ranks,num in counts.items():
        e=sum((2*r+3)*(1+r-t) for r,t in zip(ranks,ranks[1:]))
        assert num<=2**e
    return counts

def prod_count(n):
    a=1
    for i in range(1,n+1):a*=2**i+1
    return a
if __name__=='__main__':
    injection()
    print('phase and CCX identities passed')
    print('paired cell checks',paired())
    for n in range(1,4):print(n,states(n))
