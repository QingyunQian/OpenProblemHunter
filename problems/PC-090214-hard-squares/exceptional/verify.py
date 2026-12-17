"""Exact checks of witnesses and leading symbols. No external Python packages."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json

root = Path(__file__).resolve().parent
swap = str.maketrans('UD','DU')
def sign(w): return (-1)**(w.count('U')+w.count('D'))
def valid(w):
    return all(a in 'IUDX' for a in w) and all(
        not ('IUDX'.index(a) & 'IUDX'.index(b)) for a,b in zip(w,w[1:]))
def parse(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs)
    return d
def load(name):
    d=json.loads((root/name).read_text(),object_pairs_hook=parse)
    assert d['z']==-1
    for w,v in d['terms'].items():
        assert w and w.strip("I")==w and valid(w) and type(v) is int and v
    return d['terms']

def transform(q):
    # Zhang-Cui local replacement, from their reduction.md.
    out=defaultdict(int)
    for w,value in q.items():
        word="II"+w+"II"
        states={"":value}
        for i in range(1,len(word)-1):
            a=word[i]
            if a=='I' and (word[i-1] in 'DX' or word[i+1] in 'DX'):
                choices=[('I',1),('U',-1),('X',-1)]
            else:
                choices={'I':[('I',1)],'U':[('U',1)],'D':[('I',1),('D',1),
                         ('X',-2),('U',-1)],'X':[('U',1),('X',1)]}[a]
            states={s+b:c*d for s,c in states.items() for b,d in choices
                    if valid(s[-1:]+b)}
        for s,c in states.items():out[s.strip("I")]+=c
    return {k:v for k,v in out.items() if v}

def sharp(q): return {w.translate(swap):sign(w)*c for w,c in q.items()}
def verify(q):
    return transform(q)==sharp(transform(sharp(q)))
def symbol(q,side):
    n=max(map(len,q))
    return {w:v for w,v in q.items() if len(w)==n and w[0]+w[-1]==side}
def lex(u): return tuple('IUDX'.index(i) for i in u)
def scaled(q,c):return {w:c*v for w,v in q.items()}
def sub(q,r):
    w=set(q)|set(r)
    return {a:q.get(a,0)-r.get(a,0) for a in w if q.get(a,0)!=r.get(a,0)}
def mul(q,r):
    return {a+b:c*d for a,c in q.items() for b,d in r.items()}
def bracket(q,r):return sub(mul(r,q),mul(q,r))

def main():
    if not __debug__:raise RuntimeError("Use Python with assertions enabled")
    a=load("minus.json")
    assert verify(a) and verify({w[::-1]:v for w,v in a.items()})
    assert not symbol(a,'DU') and not symbol(a,'UU') and not symbol(a,'DD')
    x=symbol(a,'UD')
    assert min(x,key=lex)=='UIIID' and x['UIIID']==-1
    bad=dict(a)
    bad['U']+=1
    assert not verify(bad)
    print("width 5: proposal, reversal and altered-coefficient negative control PASS")
    for n in (9,10):
        pair=[]
        for e in (1,-1):
            q=load(f'charge{n}_{e}.json')
            assert max(map(len,q))==n and sharp(q)==scaled(q,e)
            assert verify(q) and not symbol(q,'UU') and not symbol(q,'DD')
            print('width',n,'sector',e,'terms',len(q),'exact commutator PASS')
            pair.append(q)
        u,v=pair
        assert symbol(u,'UD') and symbol(u,'DU')
        assert symbol(v,'UD')==scaled(symbol(u,'UD'),(-1)**n)
        assert symbol(v,'DU')==scaled(symbol(u,'DU'),-(-1)**n)
        print('width',n,'independent top orientations PASS')
        if n==9:
            y=symbol(u,'UD')
            assert min(y,key=lex)=='U'+'I'*7+'D' and y['U'+'I'*7+'D']==1
            assert min(bracket(x,y),key=lex)=='U'+'I'*7+'DUIIID'
            print('UD support sizes',len(x),len(y),'lex minima',min(x,key=lex),min(y,key=lex))
            print('width 14 leading commutator nonzero PASS')
if __name__=='__main__':main()

