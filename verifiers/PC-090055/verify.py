# SPDX-License-Identifier: Apache-2.0
"""PC-90055. Sparse exact certificates for finite lower bounds on F(k).

Python 3.11+, standard library. Use --example for JSON, --self-test for controls,
or a JSON filename to certify. Result lower2 is a lower bound on the SQUARE of
the normalized commutator. No universal upper bound or order claim follows.

JSON fields
  n = 1..512 battery qubits, aux = 0..128 ancillary qubits, k = 1..n
  B, C = nonempty arrays of [sites, [[weight,Pauli],...]].
    sites lists distinct increasing zero-based battery sites of the supplied
    support. Pauli strings use IXYZ, first n slots battery, then aux on C only.
    One B group per support. C may have repeated supports and pure-aux terms.
    Each group must be nonzero, with <=128 total Pauli terms per Hamiltonian.
  proof = up to 256 signed commuting independent Paulis [sign,Pauli] on all
    qubits. Their simultaneous signed +1 projector gives a variational state.
  lower2 = strict positive claimed squared lower bound. Weights and lower2
    are integers or fraction strings, numerator and denominator <=10^18 in
    absolute value. There is a 1 MB file cap and a common denominator cap.
    A larger-than-minimal supplied support is respected even after cancellations.

Proof. Store each Hermitian Pauli as i^|x&z| X^x Z^z. Multiplication gives
the phases in phase(). The l1 norm of coefficients after exact cancellation
in each squared Hermitian operator bounds its squared spectral norm. We charge
each battery group using an upward square root enclosure, including every
declared site. All charger groups count towards effective locality, but only
the operator sum enters its norm bound. For the numerator D=i[B,C], each
anticommuting pair contributes twice its product times i. The independent
commuting signed generators admit a common state proportional to the product
of (I+generator), since its normalized trace is one by Pauli orthogonality.
A Pauli has expectation zero unless expressible by the generators, in which
case the product sign gives its exact expectation. Ordered binary elimination
carries the Pauli phases. The absolute expectation bounds ||D|| from below.
A positive certified ratio thus gives a lower bound on F(k).

Control construction. For b>=3 battery terms use b private qubits and one
shared edge per unordered pair. Each term has Z on its private vertex and
Z or Y on its incident edges according to orientation. They anticommute.
Each charger is X on its private qubit times a different Clifford generator
on the auxiliaries. Those terms anticommute too. Only matched pairs enter
D, giving b commuting independent signed Paulis with magnitude two each.
Here k=b, g_B=2, k_eff=1, ||C||²=b. The instance realizes squared ratio b.
It tests the known square-root scale including norm cancellations.
"""
from fractions import Fraction as Q
from math import isqrt

def need(ok, msg):
    if not ok:
        raise ValueError(msg)

def integer(n, lo, hi):
    need(type(n) is int and lo <= n <= hi, 'integer range')
    return n

def rat(x):
    need(type(x) is int or (type(x) is str and len(x)<=49 and
        all(s.isascii() and s.lstrip('-').isdigit() for s in x.split('/'))), 'scalar')
    q = Q(x)
    need(max(abs(q.numerator),q.denominator) <= 10**18,'large scalar')
    return q

def pauli(word):
    need(type(word) is str and set(word)<=set('IXYZ'), 'Pauli alphabet')
    x = sum(1<<j for j,c in enumerate(word) if c in 'XY')
    z = sum(1<<j for j,c in enumerate(word) if c in 'YZ')
    return x,z

def phase(p,q):
    x,z = p
    a,b = q
    k = ((x&z).bit_count()+(a&b).bit_count()+2*(z&a).bit_count()
         -((x^a)&(z^b)).bit_count())
    return k%4,(x^a,z^b)

def add(d,p,a):
    d[p] = d.get(p,0)+a
    if not d[p]:
        del d[p]

def upper_square(d):
    # norm of Hermitian real Pauli sum squared is bounded by l1 of its square.
    sq = {}
    items = list(d.items())
    for i,(p,a) in enumerate(items):
        add(sq,(0,0),a*a)
        for q,b in items[:i]:
            k,w = phase(p,q)
            if k%2 == 0:
                add(sq,w,(2 if k==0 else -2)*a*b)
    return sum(map(abs,sq.values()))

def root(u):
    scale = 10**18
    m = isqrt(u.numerator * scale**2 // u.denominator)
    return Q(m + (m*m*u.denominator < u.numerator * scale**2), scale)

def verify(r):
    from math import lcm
    need(set(r)==set('n aux B C proof lower2 k'.split()),'fields')
    n = integer(r['n'],1,512)
    k = integer(r['k'],1,n)
    size = n + integer(r['aux'],0,128)
    target = rat(r['lower2'])
    need(target>0, 'target')
    load = [Q(0)]*n
    den = 1

    def parse(groups, battery):
        nonlocal den
        need(type(groups) is list and 1<=len(groups)<=128, 'groups')
        out,seen,count,ke = {},set(),0,0
        for support,terms in groups:
            need(type(support) is list and len(support)<=n, 'support')
            for j in support:
                integer(j,0,n-1)
            need(support==sorted(set(support)), 'site order')
            mask = sum(1<<i for i in support)
            if battery:
                need(mask not in seen and len(support)<=k, 'battery group')
                seen.add(mask)
            need(type(terms) is list and len(terms)+count<=128,'size')
            count += len(terms)
            d = {}
            for item in terms:
                need(type(item) is list and len(item)==2, 'term pair')
                a,w = item
                p = pauli(w)
                need(len(w)==(n if battery else size),'dimension')
                need(not (p[0]|p[1]) & ((1<<n)-1-mask), 'off support')
                q = rat(a)
                den = lcm(den,q.denominator)
                need(den.bit_length()<=160, 'denominator')
                add(d,p,q)
            need(d,'zero term')
            if battery:
                cost = root(upper_square(d))
                for j in support:
                    load[j] += cost
            else:
                ke = max(ke,sum(load[j]>0 for j in support))
            for p,q in d.items():
                add(out,p,q)
        return out,ke

    B,_ = parse(r['B'],True)
    C,ke = parse(r['C'],False)
    g = max(load)
    need(g and ke and C, 'zero denominator')
    norm2 = upper_square(C)
    need(type(r['proof']) is list and len(r['proof'])<=256,'proof size')
    pivot = {}
    def reduce(p):
        v = p[0] | (p[1]<<size)
        sign = 1
        while v and (i:=v.bit_length()-1) in pivot:
            q,s = pivot[i]
            h,p = phase(p,q)
            if h%2:
                return None,0
            sign *= s * (1 if h==0 else -1)
            v = p[0] | (p[1]<<size)
        return p,sign
    for s,w in r['proof']:
        p = pauli(w)
        need(integer(s,-1,1)!=0 and len(w)==size, 'generator format')
        need(all(phase(p,q)[0]%2==0 for q,_ in pivot.values()), 'noncommuting')
        p,t = reduce(p)
        v = p[0] | (p[1]<<size)
        need(v,'dependent')
        pivot[v.bit_length()-1] = (p,s*t)
    D = {}
    for p,a in B.items():
        for q,b in C.items():
            h,w = phase(p,q)
            if h%2:
                add(D,w,(-2 if h==1 else 2)*a*b)
    need(len(D)*len(pivot)<=600000,'work cap')
    ans = Q(0)
    for p,a in D.items():
        v,s = reduce(p)
        if v==(0,0):
            ans += a*s
    bound = ans**2 / (ke*ke*g*g*norm2)
    need(bound>=target,'unsupported bound')
    return dict(valid=True,k=k,k_eff=ke,g_upper=str(g),C_norm_squared_upper=str(norm2),
                expectation=str(ans),lower2=str(bound))

def example(b=6):
    from itertools import combinations
    edges = list(combinations(range(b),2))
    n = b+len(edges)
    m = (b+1)//2
    B,C,G = [],[],[]
    for i in range(b):
        s = ['I']*n
        s[i]='Z'
        for j,(u,v) in enumerate(edges):
            if i in (u,v):
                s[b+j]='Z' if i==u else 'Y'
        B.append([[j for j,c in enumerate(s) if c!='I'],[[1,''.join(s)]]])
        a = ('Z'*(i//2)+'XY'[i%2]).ljust(m,'I')
        C.append([[i],[[1,('I'*i+'X').ljust(n,'I')+a]]])
        s[i]='Y'
        G.append([-1,''.join(s)+a])
    return dict(k=b,n=n,aux=m,B=B,C=C,proof=G,lower2=b)

def test():
    for b in (3,6,16,30):
        r = verify(example(b))
        need(r['lower2']==str(b) and r['expectation']==str(2*b),'family')
        print(b,r)
    x = dict(n=3,aux=1,k=1,B=[[[0],[[1,'ZII'],[1,'XII']]],[[1],[[1,'IZI']]]],
             C=[[[0,1,2],[[1,'XXIX']]], [[],[['1/3','IIIZ']]]],
             proof=[[-1,'YXIX'],[-1,'XYIX']],lower2='17/10')
    print(verify(x))
    base=example()
    malformed=example()
    a,p=malformed['B'][0][1][0]
    malformed['B'][0][1][0]={str(a):False,p:False}
    malformed_str=dict(n=1,k=1,aux=0,B=[[[0],['1Z']]],C=[[[0],[[1,'X']]]],
                       proof=[[-1,'Y']],lower2=4)
    for r in [malformed,malformed_str,dict(base,k=5),dict(base,n=7),dict(base,lower2='6000000000000001/1000000000000000'),
              dict(base,proof=[]),dict(base,proof=base['proof']*2),dict(base,aux=False),
              dict(base,C=[ [[],base['C'][0][1]] ]),dict(base,B=base['B']*2),
              dict(x,proof=[[-1,'YXIX'],[1,'XXIX']]),dict(x,lower2=2),
              dict(x,C=x['C']+[[[0,1,2],[[-1,'XXIX']]],[[],[['-1/3','IIIZ']]]]),
              dict(base,C=[[[0],[[1,'A']]]])]:
        try:
            verify(r)
        except ValueError as e:
            print('reject',e)
        else:
            raise RuntimeError('false acceptance')
    print('PASS 5 positives and 14 negatives')
def unique(pairs):
    d = dict(pairs)
    need(len(d) == len(pairs), 'repeated key')
    return d

def main():
    import json, sys
    need(len(sys.argv) == 2, 'use --self-test, --example, or file.json')
    arg = sys.argv[1]
    if arg == '--example':
        print(json.dumps(example()))
    elif arg == '--self-test':
        test()
    else:
        with open(arg, 'rb') as src:
            data = src.read(1000001)
        need(len(data) <= 1000000, 'oversize')
        print(json.dumps(verify(json.loads(data.decode(), object_pairs_hook=unique))))

if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        import json,sys
        print(json.dumps(dict(valid=False, reason=str(error)[:160])))
        sys.exit(1)
