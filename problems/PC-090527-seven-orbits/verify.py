"""From the 7 seeds only. Python 3.10+, standard library. No search needed."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys

SEEDS = [(0,0,0), (23,49,1), (30,46,14), (5,55,13),
         (17,2,7), (3,19,3), (16,53,6)]
N = 245
def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")

def generate():
    # Binary polynomial basis, least significant bit is the constant term.
    table = []
    x = 1
    for _ in range(4095):
        table.append(x)
        x <<= 1
        if x & 4096:
            x ^= 0x1053
    require(x == 1 and set(table) == set(range(1,4096)))
    def column(u,v,w):
        return sum(table[e % 4095] << (12*i)
                   for i,e in enumerate((u,65*v,273*w)))
    for a,b,c in SEEDS:
        for j in range(35):
            yield tuple(column(a+117*j+1365*t, b+9*j+21*t, c+3*j+5*t)
                        for t in range(3))

def independent(rows):
    pivots = {}
    for x in rows:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                yield x
                break
            x ^= pivots[k]

def symp(a,b):
    return (((a>>N)&b) ^ ((b>>N)&a)).bit_count() % 2

def unpack(q):
    return [(i, 'IXZY'[((q>>i)&1)+2*((q>>(N+i))&1)])
            for i in range(N) if ((q|(q>>N))>>i)&1]

def main():
    cols = list(generate())
    require(len(cols)==N and all(a and b and c and a^b==c for a,b,c in cols))
    rows = list(independent(sum(((a>>r)&1)<<(N+i) | ((b>>r)&1)<<i
                                for i,(a,b,_) in enumerate(cols)) for r in range(36)))
    require(len(rows)==22 and all(not symp(a,b) for a in rows for b in rows))
    print('n, rank, k, symplectic Gram rank', N, len(rows), N-len(rows), 0)
    letters = [(1,1<<N,1|(1<<N))]*N
    one = [[(v, m<<i) for v,m in zip(col,letters[i])] for i,col in enumerate(cols)]
    syn = {0:0}
    def record(s,e):
        require(s not in syn)
        syn[s]=e
    for i in range(N):
        for s,e in one[i]:
            record(s,e)
            for j in range(i):
                for t,f in one[j]:
                    record(s^t,e^f)
    require(len(syn)==269746)
    print('Distinct syndromes through weight two',len(syn))
    # Check a weight-five logical operator in the binary row representation.
    for j,k in combinations(range(1,N),2):
        a,u = one[0][0]
        for b,v in one[j]:
            for c,w in one[k]:
                if a^b^c in syn:
                    op = u^v^w^syn[a^b^c]
                    if len(unpack(op))!=5:
                        continue
                    require(all(not symp(op,g) for g in rows))
                    if len(list(independent(rows+[op])))==23:
                        print('Logical',unpack(op))
                        return rows
    raise ArithmeticError("weight-five witness missing")

if __name__=='__main__':
    rows = main()
    # Materialized binary rows, X followed by Z. Column zero is leftmost.
    data = ''.join(format(g,'0490b')[::-1]+'\n' for g in rows)
    path = Path(__file__).with_name('rows.txt')
    if sys.argv[1:]==['--export']:
        path.write_text(data)
    require(path.read_text()==data)
    print('Binary file agrees. PASS')
