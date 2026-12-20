"""Check the whole cubic catalogue and generate the pointed cases."""
from collections import Counter
from math import prod
import json
from pathlib import Path
import subprocess
import sys

def rank(xs):
    table = {}
    for x in xs:
        while x:
            i = x.bit_length()
            if i not in table:
                table[i] = x
                break
            x ^= table[i]
    return len(table)

def images(frame):
    assert len(frame)==8 and all(0<=j<128 for j in frame)
    seq = [frame[0]]
    for a in frame[1:]:
        seq += [x^a for x in seq]
    assert len(set(seq)) == 128
    return seq

def mask(Y):
    return sum(1<<i for i in Y)

def orbit_reps(Y, generators):
    reps = list(range(128))
    def root(x):
        while x!=reps[x]:
            x = reps[x]
        return x
    for frame in generators:
        f = images(frame)
        assert sorted(f[y] for y in Y)==Y
        for x,y in enumerate(f):
            reps[root(y)] = root(x)
    domain = Y if len(Y)==56 else range(128)
    return sorted({root(x) for x in domain})

def main():
    lines = Path(sys.argv[1]).read_text().splitlines()
    supports = []
    for s in lines:
        w,*mon = map(int,s.split())
        assert len(set(mon))==len(mon)
        assert all(0<=m<128 and m.bit_count()<=3 for m in mon)
        Y = [x for x in range(128) if sum(x&m==m for m in mon)%2]
        assert len(Y)==w
        supports.append(Y)
    data = ''.join('7 %x\n'%mask(Y) for Y in supports)
    ans = subprocess.run([sys.argv[2]],input=data,text=True,stdout=subprocess.PIPE,check=True)
    group = 128*prod(128-(1<<i) for i in range(7))
    seen = set()
    mass = 0
    counts = Counter()
    with open('sets','w') as full, open('jobs','w') as out:
        for j,(Y,line) in enumerate(zip(supports,ans.stdout.splitlines(),strict=True)):
            row = json.loads(line)
            c = int(row['canonical_mask'],16)
            assert row['m']==7 and c not in seen
            seen.add(c)
            assert mask(x for k,x in enumerate(images(row['frame'])) if c>>k&1)==mask(Y)
            d = row['stabilizer_order']
            assert d>0 and group%d==0
            mass += group//d
            if len(Y) not in (48,56):
                continue
            r = rank(y^Y[0] for y in Y)
            counts[len(Y),r,'supports'] += 1
            origins = orbit_reps(Y,row['generators'])
            counts[len(Y),r,'pointings'] += len(origins)
            if r!=7:
                assert len(Y)==48 and r==6
                continue
            print(j,len(Y),*Y,file=full)
            for o in origins:
                print(j,o,len(Y),*Y,file=out)
    assert mass==1<<64 and len(seen)==3486
    print('Distinct cubic classes',len(seen),'orbit mass',mass)
    print('Weight, affine rank, counts', sorted(counts.items()))
    assert all(len(y)%4==0 for y in supports)
    assert counts[56,7,'pointings']==7869 and counts[48,7,'pointings']==1772

if __name__=='__main__':
    main()
