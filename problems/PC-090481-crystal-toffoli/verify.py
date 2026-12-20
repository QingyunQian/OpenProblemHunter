"""Stand-alone bit-parallel audit against the two QArena group tables."""
import base64,json,sys,struct
from pathlib import Path

def verify(board,d,tag):
    n=board['order']
    code=d['code']
    assert len(code)==n==len(set(code))
    assert all(type(v) is int and 0<=v<2048 for v in code)
    block=d[tag]
    k=block['ancillas']
    assert type(k)is int and 0<=k<=256 and len(block['ops'])<=1048576
    def pack(seq):
        raw=bytearray((len(seq)+7)//8)
        for i,b in enumerate(seq):
            raw[i//8] |= (b&1)<<(i%8)
        return int.from_bytes(raw,'little')
    if tag=='mul':
        data=base64.b64decode(board['mul_table']['data'],validate=True)
        assert len(data)==2*n*n
        y=[code[t] for t, in struct.iter_unpack('<H',data)]
        left=[c for c in code for _ in code]
        cols=[left,code*n]
        goal=[left,y]
    else:
        cols=[code]
        goal=[[code[v] for v in board['inv']]]
    size=len(cols[0])
    assert len(goal[-1])==size
    def tobits(arr):
        return [pack([x>>i for x in a])for a in arr for i in range(11)]
    wire=tobits(cols)+[0]*k
    ones=(1<<size)-1
    phase=[0]
    pending=set()
    cost=0
    arity=dict(X=1,CX=2,CCX=3,MX=1,RZ=1,PZ=1,PCZ=2)
    for line in block['ops']:
        name,*args=line
        t=arity[name]
        u=args[:t]
        assert len(set(u))==t and all(type(i)is int and 0<=i<len(wire) for i in u)
        assert len(args)==t+2*(name in ('PZ','PCZ'))
        if name=='RZ':
            pending.remove(u[0]);wire[u[0]]=0;continue
        assert not pending.intersection(u)
        a=wire[u[0]]
        if name=='MX':
            pending.add(u[0]);phase.append(a)
        elif name=='X':wire[u[0]]^=ones
        elif name=='CX':wire[u[1]]^=a
        elif name=='CCX':
            wire[u[2]]^=a&wire[u[1]];cost+=1
        else:
            bits,value=args[t:]
            assert type(bits)is list and bits==sorted(set(bits))
            assert type(value)is int and value in (0,1)
            if name=='PCZ':a &= wire[u[1]]
            if value==0:phase[0]^=a
            for j in bits:
                assert type(j)is int and 0<=j<len(phase)-1
                phase[j+1]^=a
    assert not pending and all(p in (0,ones)for p in phase), 'phase or reset failure'
    assert wire==tobits(goal)+[0]*k, 'wrong output or residual workspace'
    print(tag,'inputs',size,'CCX',cost,'measurements',len(phase)-1,'ancillas',k,'constant phase masks',len(phase))
    return cost
if __name__=='__main__':
    for n in (648,1080):
        name=f'sigma{n//3}x3'
        b=json.loads((Path(sys.argv[1])/(name+'.json')).read_bytes())
        d=json.loads(Path('order%d.json'%n).read_bytes())
        assert b['order']==n
        m=verify(b,d,'mul')
        i=verify(b,d,'inv')
        print(name,'joint cost',12*m+6*i)
        # Falsification control. Drop the first new phase correction.
        ops=d['inv']['ops']
        j=next(i for i,x in enumerate(ops)if x[0]=='PCZ' and ops[i-1][0]=='MX' and ops[i-1][1]>=13)
        ops.pop(j)
        try:verify(b,d,'inv')
        except AssertionError as e:
            assert str(e)=='phase or reset failure'
            print('Rejected missing phase correction')
        else:raise AssertionError('negative control accepted')
