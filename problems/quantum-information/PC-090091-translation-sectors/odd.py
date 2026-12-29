"""Small lifts of projection stabilizers."""
from quartet import *
from itertools import product
P={};relations=[0]
for i,v in enumerate(x):
    c=1<<i
    while v:
        j=v.bit_length()-1
        if j not in P:
            P[j]=(v,c);break
        b,d=P[j];v^=b;c^=d
    if not v:relations+=[r^c for r in relations]
assert len(relations)==4
def decomposition(v):
    c=0
    while v:
        b,d=P[v.bit_length()-1]
        v^=b;c^=d
    return min((c^a for a in relations),key=int.bit_count)
def short(v):
    c=decomposition(v)
    idx=[i for i in range(135) if c>>i&1]
    if len(idx)>8:return len(idx),999
    best=1080
    for t in product(K,repeat=len(idx)-1):
        f=0
        for j,h in zip(idx,(0,)+t):f^=p.HX[lift(j,h)]
        best=min(best,f.bit_count())
        if best==v.bit_count():break
    return len(idx),best
def main():
    payload=('14\n'+'\n'.join(' '.join(map(str,r)) for r in Z)+'\n').encode()
    result=subprocess.run(['./minimal'],input=payload,capture_output=True,check=True)
    print(result.stderr.decode().strip())
    print('streams sha256',hashlib.sha256(result.stdout).hexdigest())
    stats=Counter()
    for l in result.stdout.decode().splitlines():
        token,*ind=l.split()
        assert token=='C'
        block=list(map(int,ind));w=p.word(block)
        assert all((w&a).bit_count()%2==0 for a in z)
        n,k=short(w)
        assert len(ind) in (6,10,12,14)
        assert k<=len(ind)+(2 if len(ind)>=12 else 0)
        stats[len(ind),n,k]+=1
    print(stats)
if __name__=='__main__':main()
