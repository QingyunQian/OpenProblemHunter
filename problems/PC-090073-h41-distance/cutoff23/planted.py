"""Positive controls on synthetic matrices, separate from the H41 proof."""
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Assertions required")

source=Path('columns.txt').read_text()
original=[list(map(int,row.split())) for row in source.splitlines()]
mod=sum(1<<j for j in (20,19,17,16,14,11,10,9,6,4,3,1,0))
solver=Path('./bucket').resolve()


def column(v,p):
    # Direct convolution by positions in the 41-cycle.
    out=[0]*3
    for k,bits in enumerate(v):
        for i in range(41):
            if bits>>i & 1:
                for j in range(41):
                    if p>>j & 1:
                        out[k]^=1<<((i+j)%41)
    return out


def pattern(i):
    return ''.join(str(int(u==i)) for u in range(8))


def trial(root,f,g,kind):
    i,j=[k for k in range(8) if k not in (f,g)][:2]
    t=1+(3*f+11*g+7*kind)%40
    cols=original[:]
    if kind==0:
        a=cols[i]
    elif kind==1:
        a=column(cols[i],mod)
    else:
        a=column(cols[f],(1<<4)|1)
    b=column(cols[f],1<<9)
    cols[i]=a
    cols[j]=column([x^y for x,y in zip(a,b)],1<<(41-t))
    # Check every shift and every free completion of weight 0 or 1 directly.
    free={(0,0,0):[]}
    for k in (f,g):
        for s in range(41):
            c=tuple(column(cols[k],1<<s))
            assert c not in free
            free[c]=[41*k+s]
    hits=[]
    for s in range(41):
        res=tuple(x^y for x,y in zip(cols[i],column(cols[j],1<<s)))
        if res in free:
            hits.append(sorted([41*i,41*j+s]+free[res]))
    assert hits==[sorted([41*i,41*j+t,41*f+9])]
    (root/'columns.txt').write_text(''.join(' '.join(map(str,row))+'\n' for row in cols))
    (root/'plan3.txt').write_text(f'{f} {g} 1 1 {pattern(i)} 1 {pattern(j)}\n')
    p=run([solver,'3',str(f),str(g)],cwd=root,text=True,capture_output=True)
    assert p.returncode==19,(f,g,kind,p.stdout,p.stderr)
    assert p.stdout.split()==['WORD','3',*map(str,hits[0])]


with TemporaryDirectory() as tmp:
    for f,g in combinations(range(8),2):
        for kind in range(3):
            trial(Path(tmp),f,g,kind)
assert Path('columns.txt').read_text()==source
print("Planted controls passed for 28 pairs x 3 determinant cases")
