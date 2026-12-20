"""Exact forward substitution for measurement-assisted group circuits."""
from pathlib import Path
import sys, json
from collections import defaultdict

def plan(code, tag, block):
    n = len(code)
    m = n if tag=='inv' else n*n
    ones = (1<<m)-1
    cols = [sum(((x>>i)&1)<<j for j,x in enumerate(code)) for i in range(11)]
    if tag=='mul':
        cols = [v*(ones//((1<<n)-1)) for v in cols]+[
            sum(((x>>i)&1)*((1<<n)-1)<<(n*j) for j,x in enumerate(code)) for i in range(11)]
    pivots = {}
    def add(x, name):
        labels = {name}
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x,labels
                return None
            y,u = pivots[k]
            x ^= y
            labels ^= u
        return sorted(labels-{name})
    add(ones,-100)
    for i,x in enumerate(cols):
        add(x,-1-i)
    cols += [0]*block['ancillas']
    dep = {}
    for i,(op,*a) in enumerate(block['ops']):
        if op=='CCX':
            prod = cols[a[0]]&cols[a[1]]
            rel = add(prod,i)
            if rel is not None:dep[i]=rel
            cols[a[2]] ^= prod
        elif op=='X':cols[a[0]] ^= ones
        elif op=='CX':cols[a[1]] ^= cols[a[0]]
        elif op=='RZ':cols[a[0]]=0
        else:assert op in ('MX','PZ','PCZ')
    return dep

def emit(code,tag,block):
    dep=plan(code,tag,block)
    ops=[]
    old=block['ancillas']
    start=old+(11 if tag=='inv' else 22)
    buf={i:start+j for j,i in enumerate(dep)}
    taps=defaultdict(list)
    for i,rel in dep.items():
        for j in rel:
            if j==-100:ops.append(['X',buf[i]])
            elif j<0:ops.append(['CX',-1-j,buf[i]])
            else:
                assert j<i and j not in dep
                taps[j].append(buf[i])
    remap=[]
    records=0
    for i,line in enumerate(block['ops']):
        op,*a=line
        if i in dep:
            assert op=='CCX'
            x,y,t=a
            b=buf[i]
            ops += [['CX',b,t],['MX',b],['PCZ',x,y,[records],1],['RZ',b]]
            records+=1
        elif op=='CCX':
            for b in taps[i]:ops.append(['CX',a[2],b])
            ops.append(line)
            for b in taps[i]:ops.append(['CX',a[2],b])
        elif op in ('PZ','PCZ'):
            ops.append(line[:-2]+[[remap[m]for m in a[-2]],a[-1]])
        else:
            if op=='MX':
                remap.append(records)
                records+=1
            ops.append(line)
    m=sum(x[0]=='CCX' for x in ops)
    print(tag,'input CCX',m+len(dep),'eliminated',len(dep),'kept',m,'wires added',len(dep),'operations',len(ops))
    return dict(ancillas=old+len(dep),ops=ops)

if __name__=='__main__':
    for id in [4796,4795]:
        orig=json.loads((Path(sys.argv[1])/f'{id}.json').read_bytes())
        code=orig['code']
        print('Order',len(code))
        out=dict(code=code)
        for tag in ('mul','inv'):out[tag]=emit(code,tag,orig[tag])
        Path(f'order{len(code)}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
