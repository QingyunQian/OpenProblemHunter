"""Negative controls for the cover verifier. Does not modify any input."""
from pathlib import Path
from verify import read, full, leaf, K, H
rows=read(Path(__file__).with_name('cover.txt'))
p=next(p for p,row in rows.items() if len(row)==50)
lo,hi=[0,-2*K,0,-2*K],[5*K,2*K,5*K,2*K]
for k,b in enumerate(p):
    j=k%4
    (hi if b=='0' else lo)[j]=(lo[j]+hi[j])//2
def reject(name,func):
    try:func()
    except ArithmeticError as e:
        print('rejected',name,str(e)[:84])
        return
    raise ArithmeticError('unexpected acceptance',name)
leaf(lo,hi,rows[p])
reject('drop crossing disjunction',lambda:leaf(lo,hi,rows[p][:25]))
reject('declare distant box local',lambda:leaf(lo,hi,()))
reject('inflate a displacement',lambda:leaf(lo,hi,(100*H,)+rows[p][1:]))
reject('empty certificate',lambda:full({}))
print('PASS: four negative controls')
