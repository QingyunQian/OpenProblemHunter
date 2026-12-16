# SPDX-License-Identifier: Apache-2.0
"""PC-90108. Exact robust real-qubit separation from three messages.

Python 3.11+, standard library. Run with --example to print JSON,
--self-test for controls, or a JSON file. File limit 1 MB. Required keys:
states = 4..48 rational Bloch pairs [z,x], state (I+z Z+x X)/2.
tests = 1..72 arrays of 2..6 effects, each [a,b,c] represents a I+b Z+c X.
weights[y][b][i] = integer score coefficient for question y, answer b,
  preparation i. Integers have magnitude <=10^9. Rationals are integers
  or fraction strings, numerator and denominator bounded by 10^20.
core = list of distinct test indices (0-based) with product of outcome
  counts <=131072. This is an optimization hint, not a protocol restriction.
prices = one signed integer per preparation. unit = nonnegative integer.
encoder = list of class labels 0,1,2 attesting that 3*unit+sum(prices)
  is attained. Unused labels are permitted. The sum is an unnormalized score.
noise = [s,t] certifies strict separation throughout common preparation
  white-noise fraction [0,s] and independently common measurement noise
  fraction [0,t]. Mix states with I/2 and each POVM with equal effects.
margin = positive rational lower bound on the score excess in this box.

Classical proof. Pre-sampling all local choices reduces shared randomness
to convex mixtures of deterministic tables. For any one message, let S
be the class of inputs using it. Subtract price[i] once for each i in S.
Loop over all answers of this message to core tests. On each remaining
test first credit every i its own best coefficient, then debit a loss:
the minimum over answers of a sum over S of nonnegative regrets. The loss
is monotone under inclusion, even for nonsymmetric, signed input scores.
Thus removing every nonpositive provisional credit cannot hurt the class.
For the surviving positive list, at any search node hold some inputs fixed
and the suffix undecided. The upper bound credits the entire suffix and
charges only the losses on the fixed subset. Branch on inclusion and
omission if necessary. For all classes this proves score net of prices
<= unit. Prices sum once across all three messages. Reoptimizing Bob on
the supplied partition proves equality. Running out of budget rejects.
The work limit is 45,000,000 for visited nontrivial branch nodes times
(1 + total number of stored distinct nonzero regret groups by test and
outcome, omitting tests with pointwise dominant answers).
A state-effect probability is affine in each of the two noise parameters
separately. The four corner bounds extend to the entire rectangle.

Fixture attribution. The binary shifts (credited to Zixuan He in #1275),
triple tests, 32 rational directions, measurement formulas and attaining
partition are from Xinglang Zhang and Zhiqing Cui, Physics Commons #1275,
https://github.com/DelicateNorman/pc-90108/blob/6e0ec83cd593c0168b4da587dd38d7da1676dddf/proof.md
(CC BY 4.0 text/data). This fixture changes the binary diagonal penalty
from 4 to 8/3 and multiplies the complete score by three. It tests both
noise sources at once. The general checker does not require that structure.
"""
from fractions import Fraction as Q
from math import prod

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def array(a,n):
    need(type(a) is list and len(a)==n,'array')
    return a

def integer(x):
    need(type(x) is int and abs(x)<=10**9,'integer')
    return x

def rat(x):
    need(type(x) is int or (type(x) is str and len(x)<=50 and
         all(z.isascii() and z.lstrip('-').isdigit() for z in x.split('/'))),'rational')
    v=Q(x)
    need(max(abs(v.numerator),v.denominator)<=10**20,'large scalar')
    return v

def score(w,labels):
    return sum(max(sum(a[i] for i,m in enumerate(labels) if m==j) for a in t)
               for j in range(3) for t in w)

def bound(w,core,prices,U):
    n=len(prices)
    need(prod(len(w[y]) for y in core)<=131072,'core size')
    credit=[-p for p in prices]
    losses=[]
    for y,test in enumerate(w):
        if y in core:
            continue
        top=list(map(max,zip(*test)))
        credit=[a+b for a,b in zip(credit,top)]
        compressed=[]
        for a in test:
            groups={}
            for i,h in enumerate(top):
                d=h-a[i]
                if d:
                    groups[d]=groups.get(d,0)|(1<<i)
            if not groups:
                break
            compressed.append(list(groups.items()))
        else:
            losses.append(compressed)
    nodes=leaves=0
    work=sum(len(row) for t in losses for row in t)
    def branch(order,j,S,possible):
        nonlocal nodes
        if possible<=U:
            return
        nodes+=1
        need(nodes*(work+1)<=45000000,'search budget')
        v=possible
        for test in losses:
            debit=possible-U
            for row in test:
                cost=0
                for d,m in row:
                    cost+=d*(m&S).bit_count()
                    if cost>=debit:
                        break
                if cost<debit:
                    debit=cost
                    if debit==0:
                        break
            v-=debit
            if v<=U:
                return
        need(j<len(order),'unit exceeded')
        delta,i=order[j]
        branch(order,j+1,S|(1<<i),possible)
        branch(order,j+1,S,possible-delta)
    def walk(k,z):
        nonlocal leaves
        if k<len(core):
            for a in w[core[k]]:
                walk(k+1,[u+v for u,v in zip(a,z)])
        else:
            leaves+=1
            if (possible:=sum(t for t in z if t>0))>U:
                branch(sorted(((t,i) for i,t in enumerate(z) if t>0),reverse=True),0,0,possible)
    walk(0,credit)
    return leaves,nodes

def verify(r):
    need(type(r) is dict and set(r)==set('states tests weights core prices unit encoder noise margin'.split()),'fields')
    states,tests,w=r['states'],r['tests'],r['weights']
    need(type(states) is type(tests) is list and 4<=len(states)<=48 and 1<=len(tests)<=72,'size')
    n=len(states)
    array(w,len(tests))
    z=[]
    for state in states:
        a,b=map(rat,array(state,2))
        need(a*a+b*b<=1,'preparation')
        z.append((a,b))
    ca=cb=cc=Q(0)
    for y,t in enumerate(tests):
        need(type(t) is list and 2<=len(t)<=6,'POVM size')
        array(w[y],len(t))
        d=e=f=Q(0)
        for row,ws in zip(t,w[y]):
            u,v,h=map(rat,array(row,3))
            need(u>=0 and u*u>=v*v+h*h,'PSD')
            d+=u
            e+=v
            f+=h
            for (a,b),c in zip(z,array(ws,n)):
                ca+=integer(c)*u
                cb+=c*(v*a+h*b)
                cc+=Q(c,len(t))
        need((d,e,f)==(1,0,0),'POVM sum')
    U=integer(r['unit'])
    need(U>=0,'empty class')
    prices=list(map(integer,array(r['prices'],n)))
    C=3*U+sum(prices)
    enc=array(r['encoder'],n)
    need(all(integer(x) in range(3) for x in enc) and score(w,enc)==C,'attainment')
    s,t=map(rat,array(r['noise'],2))
    margin=rat(r['margin'])
    need(0<=s<=1 and 0<=t<=1 and margin>0,'thresholds')
    worst=min((1-y)*(ca+(1-x)*cb)+y*cc for x in [0,s] for y in [0,t])
    need(worst-C>=margin,'quantum margin')
    core=r['core']
    need(type(core) is list and all(0<=integer(j)<len(tests) for j in core)
         and len(core)==len(set(core)),'core indices')
    leaves,nodes=bound(w,core,prices,U)
    return dict(valid=True,exact_classical=C,quantum=str(ca+cb),worst=str(worst),
                gap=str(worst-C),decoders=leaves,branch_nodes=nodes)

def example():
    p=[(5525,0),(5427,1036),(5100,2125),(4557,3124),
       (3952,3861),(3124,4557),(2125,5100),(1036,5427)]
    for _ in range(3):
        p.extend([(-b,a) for a,b in p[-8:]])
    z=[(Q(a,5525),Q(b,5525)) for a,b in p]
    def effect(x,m):
        return [str(m),str(-m*z[x][0]),str(-m*z[x][1])]
    tests=[]
    weights=[]
    for j in range(16):
        tests.append([effect(j+16,Q(1,2)),effect(j,Q(1,2))])
        row=[[0]*32 for i in range(2)]
        for i in range(32):
            for h in [-6,-5,5,6]:
                l=(i+h)%32
                if l%16==j:
                    row[l//16][i]+=3
                    row[1-l//16][i]-=3
            if i%16==j:
                row[1-i//16][i]-=8
        weights.append(row)
    for i in range(32):
        k=[i,(i+6)%32,(i+18)%32]
        def det(a,b):
            return p[a][0]*p[b][1]-p[a][1]*p[b][0]
        h=[det(k[j-2],k[j-1]) for j in range(3)]
        tests.append([effect(j,Q(a,sum(h))) for a,j in zip(h,k)])
        weights.append([[-6*int(x==j) for x in range(32)] for j in k])
    return dict(states=[[str(a),str(b)] for a,b in z],tests=tests,weights=weights,
                core=list(range(16)),prices=[0]*32,unit=60,encoder=[0]*10+[1]*11+[2]*11,
                noise=['1/8000']*2,margin='1/1000')

def test():
    from copy import deepcopy
    from itertools import product
    from random import Random
    x=example()
    print(verify(x))
    # Change every score by input-dependent amounts and relabel preparations.
    y=deepcopy(x)
    y['prices']=[(j%9)-3 for j in range(32)]
    y['states'].reverse()
    y['encoder'].reverse()
    for a in y['weights']:
        for row in a:
            row.reverse()
    for row in y['weights'][-1]:
        for j,p in enumerate(y['prices']):
            row[j]+=p
    # Refine one 3-outcome test into 6 outcomes, each effect in halves.
    y['tests'][-1]=[[str(Q(v)/2) for v in e] for e in y['tests'][-1]]*2
    y['weights'][-1]*=2
    print(verify(y))
    rng=Random(137)
    for _ in range(12):
        t=[[[rng.randrange(-6,7) for _ in range(6)] for _ in range(m)] for m in [3,2,2,4]]
        p=[rng.randrange(-7,8) for _ in range(6)]
        # Optimize one-message scores directly over subsets.
        opt=max(sum(max(sum(a[i] for i in S) for a in h) for h in t)
                -sum(p[i] for i in S) for bits in product([False,True],repeat=6)
                for S in [[j for j,b in enumerate(bits) if b]])
        for core in [[],[0,3],[0,1,2,3]]:
            bound(t,core,p,opt)
            if opt:
                try:
                    bound(t,core,p,opt-1)
                except ValueError as e:
                    need(str(e)=='unit exceeded','wrong rejection')
                else:
                    raise RuntimeError('accepted underestimate')
    print('PASS 36 comparisons with independent subset maxima')
    penalty=deepcopy(x)
    for j in range(16):
        penalty['weights'][j][0][j+16]=-7
        penalty['weights'][j][1][j]=-7
    triples=deepcopy(x)
    for c in triples['weights'][16:]:
        for row in c:
            row[row.index(-6)]=-5
    psd=deepcopy(x)
    psd['tests'][0][0][1]=1
    for z in [penalty,triples,psd,dict(x,noise=['1/7000']*2),dict(x,core=[1,1]),
              dict(x,prices=[1]*32),dict(x,unit=59),dict(x,encoder=[1]*32),
              dict(x,margin=0),dict(x,states=[[1,1]]+x['states'][1:]),
              dict(x,tests=[x['tests'][0][::-1][:1]*2]+x['tests'][1:]),
              dict(x,core=list(range(48))),dict(x,noise=[0,True])]:
        try:
            verify(z)
        except ValueError as e:
            print('reject',e)
        else:
            raise RuntimeError('false acceptance')
    print('PASS 2 positive and 13 rejection controls')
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
