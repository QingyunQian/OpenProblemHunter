"""Check the five six-point sums and their dlog projections.
Python 3.10+, standard library only. Argument = arXiv v2 source .tar.gz or its anc directory.
"""
import ast
import itertools as it
import random
import re
import sys
import tarfile
from pathlib import Path

P = 1000003
assert all(P % k for k in range(2, 1001)) and P % 4 == 3

def check_flows():
    """One gluon orientation per decorated adjacent-helicity placement."""
    def count(n,edges,black,slots):
        assert len(slots)==6
        req=tuple(1+(i in black)-slots[:2].count(i) for i in range(n))
        return sum(tuple(v.count(i) for i in range(n))==req for v in it.product(*edges))

    def cyclic(n):
        return [(j,(j+1)%n) for j in range(n)]
    cases=[]
    for h in range(3):
        # p_m, external black singleton, p_j, p_k, other singleton, p_l
        word=[1,2,3,4,5,6]
        cases.append((7,[(0,1),(1,2),(2,3),(3,0),(0,4),(4,5),(5,6),(6,0)],(0,2,5),word[h:]+word[:h]))
    for a,b,c in ((2,1,0),(1,1,1),(1,2,0)):
        word=[0]+[1]*a+[2]+[3]*c+[4]+[5]*b
        for w in (word,word[::-1]):
            for h in range(6):
                cases.append((7,cyclic(7)+[(3,6)],(1,3,5),w[h:]+w[:h]))
    for a,b,reps,multiplicity in ((1,3,6,3),(2,2,3,4)):
        word=[0]+[1]*a+[2]+[3]*b
        for h in range(reps):
            cases.extend([(4,cyclic(4),(1,3),word[h:]+word[:h])]*multiplicity)
    assert len(cases)==69
    for x in cases:
        assert count(*x)==1,x
    print("Adjacent gluon flow checks",len(cases))

def orbit_counts():
    check_flows()
    rot = lambda i,h: (i-1+h)%6+1
    pairs = lambda a,b: {tuple(sorted((rot(a,h),rot(b,h)))) for h in range(6)}
    kb = pairs(1,4)
    def pent(triples):
        return {(rot(a,h),rot(b,h),rot(c,h)) for a,b,c in triples for h in range(6)
                for b,c in ((b,c),(c,b))}
    # Distinguish orientations while keeping j fixed.
    pb1 = pent([(2,4,5),(2,5,6)])
    pb2 = pent([(2,4,6)])
    assert pb1.isdisjoint(pb2)
    assert pb1 | pb2 == {(j,k,l) for j,k,l in it.permutations(range(1,7),3)
                         if (k-j)%6 in (2,3,4) and (l-j)%6 in (2,3,4)}
    def soft(p):
        return {('dp',a,b) for h in p for a,b in it.permutations(h)} | {
            ('hb',a,b) for h in p for a,b in it.permutations(h) if (b-a)%6 != 2}
    D, E = soft(pairs(2,4)), soft(pairs(2,5))
    assert D.isdisjoint(E)
    counts = list(map(len,(kb,pb1,pb2,D,E)))
    assert counts == [3,24,12,18,12]
    print("Decorated cut labels",counts,sum(counts))

def load(fname):
    if Path(fname).is_dir():
        return {p.name:p.read_text() for p in Path(fname).glob('*.m')}
    with tarfile.open(fname) as tf:
        return {t.name.split('/')[-1]:tf.extractfile(t).read().decode() for t in tf
                if t.isfile() and t.name.endswith('.m') and 'anc/' in t.name}

def columns(source, expected):
    source = re.sub(r'\(\*.*?\*\)|\s+', '', source, flags=re.S)
    head,body=source[2:-2].split('},{',1)
    labels=re.findall(r'(Rf?\[\d+\])->',head)
    assert labels == expected, labels
    out = re.split(r',(?=[^,\]]*SB\[|0,)',body)
    if len(out) != len(labels):
        out=[]
        depth=left=0
        for i,c in enumerate(body):
            if c in '([': depth+=1
            if c in ')]': depth-=1
            if c==',' and depth==0:
                out.append(body[left:i])
                left=i+1
        out.append(body[left:])
    assert len(out)==len(labels)
    return dict(zip(labels,out))

def symbol(expr):
    pat=r'([+-]?)\(?(\d+(?:/\d+)?\*)?SB\[W\[(\d+)\],W\[(\d+)\],W\[(\d+)\],W\[(\d+)\]\]\)?(?:/(\d+))?'
    ptr=0
    ans=[]
    for m in re.finditer(pat,expr):
        assert m.start()==ptr,expr[ptr:ptr+90]
        ptr=m.end()
        sign,num,*rest=m.groups()
        a,_,b=(num[:-1] if num else '1').partition('/')
        c=int(a)*pow(int(b or 1)*int(rest[-1] or 1),-1,P)*(-1 if sign=='-' else 1)
        ans.append((c%P,*map(int,rest[:4])))
    assert ptr==len(expr)
    return ans

class Dual:
    def __init__(self,u,v=0):
        self.u,self.v=u%P,v%P
    def wrap(x):
        return x if isinstance(x,Dual) else Dual(x)
    def __neg__(self):
        return Dual(-self.u,-self.v)
    def __add__(self,x):
        x=Dual.wrap(x)
        return Dual(self.u+x.u,self.v+x.v)
    __radd__=__add__
    def __sub__(self,x):
        return self+(-x)
    def __rsub__(self,x):
        return -self+x
    def __mul__(self,x):
        x=Dual.wrap(x)
        return Dual(self.u*x.u,self.u*x.v+self.v*x.u)
    __rmul__=__mul__
    def __pow__(self,n):
        return Dual(pow(self.u,n,P),n*pow(self.u,n-1,P)*self.v) if n else Dual(1)
    def __truediv__(self,x):
        return self*Dual.wrap(x)**(-1)
    def __rtruediv__(self,x):
        return x*self**(-1)
    def sqrt(self):
        a=pow(self.u,(P+1)//4,P)
        if not a or (a*a-self.u)%P:raise ValueError("nonregular root")
        return Dual(a,self.v*pow(2*a,-1,P))
    def log(self):
        return self.v*pow(self.u,-1,P)%P

def read_expr(expr):
    expr=re.sub(r'([\]\)0-9])\s+([A-Za-z0-9\(])',r'\1*\2',expr.replace('^','**'))
    expr=re.sub(r'([\]\)])\s*\(',r'\1*(',expr).replace('[','(').replace(']',')')
    a=ast.parse(expr.strip(),mode='eval')
    for node in ast.walk(a):
        if not isinstance(node,(ast.Expression,ast.BinOp,ast.UnaryOp,ast.Call,ast.Name,ast.Load,
                                ast.Constant,ast.Sub,ast.Add,ast.Pow,ast.Mult,ast.Div,ast.USub,ast.UAdd)):
            raise ValueError(expr)
        if isinstance(node,ast.Name) and node.id not in ('A','B','s','eps','r','br'):raise ValueError(expr)
        if isinstance(node,ast.Constant) and type(node.value)!=int:raise ValueError(expr)
    return compile(a,'ancillary','eval')


def inputs(src):
    letters=re.search(r'LettersDef=\{(.+?)\};',src,re.S).group(1)
    kin=re.search(r'VarInMomTwistors=\{(.+?)\};',src,re.S).group(1)
    W={int(n):read_expr(e) for n,e in re.findall(r'W\[(\d+)\]->Log\[(.+?)\](?=,\s*W\[|$)',letters,re.S)}
    assert len(W)==137
    T={tuple(map(int,l[l.index('[')+1:-1].split(','))):read_expr(e) for l,e in
       re.findall(r'(s\[\d,\d(?:,\d)?\]|eps\[\d,\d,\d,\d\])->(.+?)(?=,\s*(?:s\[|eps\[)|$)',kin,re.S)}
    return T,W

def evaluate(Z,T,W):
    cache={}
    def br(a,b,c,d):
        if (a,b,c,d) in cache:return cache[a,b,c,d]
        z,w=Z[a-1],Z[b-1]
        if c=='A' and d=='B':return z[0]*w[1]-z[1]*w[0]
        val=Dual(0)
        for i,j,k,l in it.permutations(range(4)):
            perm=i,j,k,l
            parity=sum(x>y for m,x in enumerate(perm) for y in perm[m+1:])
            val+=(-1)**parity*z[i]*w[j]*Z[c-1][k]*Z[d-1][l]
        cache[a,b,c,d]=val
        return val
    tab={k:eval(e,{'__builtins__':{}},{'br':br,'A':'A','B':'B'}) for k,e in T.items()}
    def s(*a):return tab[a]
    def r(x,y,z):return ((x-y-z)**2-4*y*z).sqrt()
    roots={1:r(s(1,2),s(3,4),s(5,6)),2:r(s(2,3),s(4,5),s(6,1))}
    env={'s':s,'eps':s,'r':roots.__getitem__}
    return {i:eval(e,{'__builtins__':{}},env).log() for i,e in W.items()}

def rank(A):
    basis={}
    for row in A:
        for i in range(len(row)):
            if row[i]%P==0:continue
            if i not in basis:
                f=pow(row[i],-1,P)
                basis[i]=[f*x%P for x in row]
                break
            row=[(x-row[i]*y)%P for x,y in zip(row,basis[i])]
    return len(basis)

def check(data):
    orbit_counts()
    def files(name,n,fl=False):
        code='Rf' if fl else 'R'
        return columns(data['gggggg'+name+'.m'],[f'{code}[{i}]' for i in range(2 if fl else 1,n+1)])
    a,b,c,d=files('mmpppp',7),files('mpmppp',13),files('mpmpppNf1',13,True),files('mppmpp',16)
    print("Ancillary labels",list(a),list(b),list(c),list(d))
    def diff(i):return symbol(b[f'R[{i}]'])+[((-x)%P,*w) for x,*w in symbol(c[f'Rf[{i}]'])]
    groups=[(3,symbol(d['R[12]'])),(6,symbol(b['R[11]'])+symbol(b['R[13]'])),
            (6,symbol(b['R[12]'])),(6,diff(2)),(3,diff(3))]+[(1,symbol(e)) for e in a.values()]
    T,W=inputs(data['definitions.m'])
    rng=random.Random(7745)
    def point():return [[rng.randrange(P) for _ in range(4)] for _ in range(6)]
    for itry in range(100):
        p=point()
        try:
            probes=[]
            for _ in range(12):
                z=[[Dual(x,y) for x,y in zip(A,B)] for A,B in zip(p,point())]
                probes.append([evaluate(z[k:]+z[:k],T,W) for k in range(6)])
            break
        except ValueError:continue
    else:raise ValueError("No regular point")
    print("Prime",P,"point",p)
    rows=[]
    for _ in range(23):
        slots=rng.choices(probes,k=4)
        row=[0]*len(groups)
        for j in range(6):
            t,u,v,w=(l[j] for l in slots)
            for k,(n,sy) in enumerate(groups):
                if j<n:row[k]+=sum(coeff*t[A]*u[B]*v[C]*w[D] for coeff,A,B,C,D in sy)
        rows.append([a%P for a in row])
    print("First row",rows[0])
    print("Rank",rank(rows))
    assert rank(rows)==12

if __name__=='__main__':
    if len(sys.argv)==1:
        orbit_counts()
        print("Projection skipped. Pass the v2 source archive or anc directory for the rank check.")
    else:check(load(sys.argv[1]))
