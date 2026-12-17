"""Combinatorics only. Give this the freshly verified output of finite.cpp."""
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import sys
patterns=('11111','111100','001111','0011100')
def need(b):
    if not b: raise ValueError('check failed')
def cyclic(w,k):
    return w*(1+k//len(w)+1)
def tab(data):
    keys={8:set(),9:set()}
    lines=data.splitlines()
    seed=Path(__file__).with_name('seeds.txt').read_text().splitlines()
    need([' '.join(l.split()[:4]) for l in lines]==seed)
    for line in lines:
        n,y,q,w,b=line.split(); n=int(n)
        need(len(w)==n and set(w)<=set('123') and all(u!=v for u,v in zip(w,w[1:])))
        s=''.join('01'[u!=v] for u,v in zip(w,w[2:]))
        need(b==min(s,s[::-1]))
        keys[n].update((s,s[::-1]))
    for n in (8,9):
        ok={s for s in map(''.join,product('01',repeat=n-2)) if all(t not in s for t in patterns)}
        need(keys[n]=={s for s in ok if '111' in s})
        print('finite',n, 'bit patterns',len(ok),'ordered words',6*len(ok))
    for n in range(1,10):
        yes=no=0
        left=[]
        for w in map(''.join,product('123',repeat=n)):
            if any(u==v for u,v in zip(w,w[1:]+w[:1])):
                no+=1; continue
            k=cyclic(w,2)
            b=''.join('01'[k[i]!=k[i+2]] for i in range(n))
            c=cyclic(b,7)
            if any(t in c for t in patterns):
                no+=1
            elif '111' not in c or (n%4==0 and '1110'*(n//4) in b+b):
                yes+=1
            else:left.append(w)
        print('cyclic',n,'yes',yes,'no',no,'undecided',len(left),left[:1])
        if n<=6 or n==8:need(not left)
def entropy():
    S=[''.join(a) for a in product('01',repeat=6) if all(t not in ''.join(a) for t in patterns)]
    v={s:1 for s in S}
    def mul(v):return {s:sum(v[(s+x)[1:]] for x in '01' if all(t not in s+x for t in patterns)) for s in S}
    for _ in range(24):v=mul(v)
    w=mul(v)
    top=max(F(w[s],v[s]) for s in S)
    print('upper growth ratio <=',top,'<',(top*100000).__ceil__()/100000)
    a=F(1839,1000)
    need(a**3<a*a+a+1)
if __name__=='__main__':
    tab(Path(sys.argv[1]).read_text())
    entropy()
