"""Read only seed.txt and build the three identical CSS blocks."""
from pathlib import Path
from itertools import combinations,product
import sys
base=Path(__file__).parent
def check(ok):
    if not ok:
        raise ArithmeticError("plane-code certificate failure")
def omega(x):
    return ((x & 85)<<1) ^ ((x & 170)>>1) ^ (x & 170)
def plane(u,s):
    return [s,s^u,s^omega(u),s^u^omega(u)]
def mask(I):
    return sum(1<<i for i in I)
def wedge(U):
    return sum((sum((x>>i&1)*(x>>j&1) for x in U)%2)<<k
               for k,(i,j) in enumerate(combinations(range(8),2)))
def solve(cols):
    piv={}
    for i,u in enumerate(cols):
        v=1<<i
        while u:
            k=u.bit_length()
            if k not in piv:
                piv[k]=(u,v)
                break
            x,y=piv[k]
            u^=x;v^=y
        check(u!=0)
    def expand(u):
        v=0
        while u:
            x,y=piv[u.bit_length()]
            u^=x;v^=y
        return v
    return expand
def generate():
    it=iter(map(int,(base/'seed.txt').read_text().split()))
    p,r=next(it),next(it)
    check((p,r)==(15,34))
    A=[plane(next(it),next(it)) for _ in range(p)]
    B=[plane(next(it),0)[1:] for _ in range(r)]
    check(not list(it))
    points=sum(A+B,[])
    n=len(points)
    check(n==162 and len(set(points))==n and min(points)>0 and max(points)<256)
    S=[mask(j for j,x in enumerate(points) if x>>i&1) for i in range(8)]
    coeff=solve([wedge(T) for T in A])
    L=[]
    for j,T in enumerate(B):
        c=coeff(wedge(T))
        L.append((7<<(4*p+3*j))|sum(15<<(4*i) for i in range(p) if c>>i&1))
    return n,S,L
def main():
    n,S,L=generate()
    R=S+L
    solve(R) # checks independence in the physical space
    for i,j,k in product(range(len(R)),repeat=3):
        check((R[i]&R[j]&R[k]).bit_count()%2==int(i==j==k and i>=len(S)))
    print('All ordered tensor entries',len(R)**3,'PASS')
    columns=[mask(i for i,row in enumerate(R) if row>>j&1) for j in range(n)]
    check(len({x&255 for x in columns}|{0})==n+1)
    for j in range(len(L)):
        a,b,c=columns[60+3*j:63+3*j]
        check(a^b^c==1<<(8+j))
    print('Independent X checks',len(S),'Z checks',n-len(R),'logical rows',len(L))
    print('Distinct nonzero X syndromes',n,'Z distance 3 with one witness per logical')
    print('Tensor conditions imply every X logical is also a Z logical.')
    print('Physical size',3*n,'logical CCZs',len(L),'ratio 243/17')
    text=''.join(format(row,'0162b')[::-1]+'\n' for row in R)
    if sys.argv[1:]==['--export']:
        (base/'rows.txt').write_text(text)
    check((base/'rows.txt').read_text()==text)
if __name__=='__main__':main()
