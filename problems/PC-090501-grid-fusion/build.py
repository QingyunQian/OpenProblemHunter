"""An explicit four-sector policy, with persistent labels compiled to local indices."""
import json
from pathlib import Path

# label a is on a horizontal seam, b on a vertical seam, c is the corner.
blocks = [(1,4,0,5),(2,7,3,6),(13,8,12,9),(14,11,15,10)]
def arm(x,i):
    return (x,i)

def star(x,n,lo=0):
    return [(x,arm(x,i)) for i in range(lo,lo+n)]

def names(g):
    return list(dict.fromkeys(x for e in g for x in e))

def grid():
    return sorted([i,j] for i in range(16) for j in range(i+1,16)
                  if abs(i//4-j//4)+abs(i%4-j%4)==1)

def compile_policy():
    nodes = {}
    def emit(key,g,pair,win,lose,name,add=()):
        assert key not in nodes
        nodes[key]=(g,pair,win,lose,name,add)

    def make(key,g,x,n,lo,done):
        # Two fresh edges, or two recursively prepared half-stars.
        y=('aux',key,n)
        if n==2:
            emit(key,g,(x,y),done,key,x,star(x,1,lo)+[(y,arm(x,lo+1))])
        else:
            make(key,g,x,n//2,lo,(key,n,1))
            make((key,n,1),g+star(x,n//2,lo),y,n//2,0,(key,n,2))
            h=g+star(x,n//2,lo)+star(y,n//2)
            emit((key,n,2),h,(x,y),done,key,x)
            # Occurrences of these auxiliary leaf labels on success are
            # resolved below using the rename dictionary.
            ren[(key,n,2)]={arm(y,i):arm(x,lo+n//2+i) for i in range(n//2)}

    ren={}
    def double(key,g,x,done,fail):
        y=('double',key)
        make(key,g+star(x,4),y,4,0,(key,'join'))
        emit((key,'join'),g+star(x,4)+star(y,4),(x,y),done,fail,x)
        ren[(key,'join')]={arm(y,i):arm(x,i+4) for i in range(4)}

    def quadrant(j,g,start,done):
        a,b,c,d=blocks[j]
        A,B=star(a,4),star(b,4)
        # Keeping both four-leaf remnants after a miss skips two preparations.
        make(start,g,b,4,0,(j,'a'))
        make((j,'a'),g+B,a,4,0,(j,'grow_a'))
        double((j,'grow_a'),g+B,a,(j,'grow_b'),(j,'a'))
        make((j,'redo_b'),g+star(a,8),b,4,0,(j,'grow_b'))
        double((j,'grow_b'),g+star(a,8),b,(j,8,0),(j,'redo_b'))
        for l in range(8,4,-1):
            def nxt(n,bit):
                return (j,n,bit) if n>4 else (j,'grow_a')
            h=g+star(a,l)+star(b,l)
            ends=(arm(a,l-1),arm(b,l-1))
            emit((j,l,0),h,ends,nxt(l-1,1),nxt(l-1,0),c)
            if l<8:
                first=[(a,c),(b,c)]
                emit((j,l,1),h+first,ends,(j,l,'feed'),nxt(l-1,1),d)
                f=g+star(a,l-1)+star(b,l-1)+first+[(a,d),(b,d)]
                y=('supply',j,l)
                make((j,l,'feed'),f,y,8,0,(j,l,'cap'))
                emit((j,l,'cap'),f+star(y,8),(d,y),done,nxt(l-1,1),d)
                ren[(j,l,'cap')]={arm(y,i):arm(d,i) for i in range(8)}
        return g+A+B+[(a,c),(b,c),(a,d),(b,d)]+star(d,8)

    def seam(g,pairs,key,done,fail):
        for i,(u,v,left) in enumerate(pairs):
            label=('link',u,v)
            stripped=[e for e in g if e[0] not in (u,v) or e[1] not in
                      [arm(x,s) for x in (u,v) for s in range(left,left+4)]]
            for n in range(4,0,-1):
                h=stripped+star(u,n,left)+star(v,n,left)
                emit((key,i,n) if i or n<4 else key,h,
                     (arm(u,left+n-1),arm(v,left+n-1)),
                     done if i+1==len(pairs) else (key,i+1,4),
                     (key,i,n-1) if n>1 else fail,label)
            g=stripped+[(u,label),(v,label)]
        return g

    g=[]
    for j in (0,2):
        g=quadrant(j,g,('begin',j),('begin',j+1))
        g=quadrant(j+1,g,('begin',j+1),('row',j))
        g=seam(g,[(blocks[j][0],blocks[j+1][0],0),(blocks[j][3],blocks[j+1][3],4)],
               ('row',j),('begin',2) if j==0 else 'finish',('begin',j))
    g=seam(g,[(4,8,0),(7,11,0),(5,9,0),(6,10,0)],'finish','end',('begin',0))
    emit('end',g,None,None,None,None)
    ids={k:i for i,k in enumerate(nodes)}
    states=[]
    for key,(g,pair,win,lose,name,add) in nodes.items():
        V=names(g)
        edges=sorted(sorted([V.index(x),V.index(y)]) for x,y in g)
        r=dict(n=len(V),edges=edges,ops=[['B'] for _ in add])
        if pair is None:
            r['ops']=[['LC',i]for i,x in enumerate(V)if type(x)==tuple]
            r['ops'].append(['KEEP',[V.index(i)for i in range(16)]])
            r['output']=list(range(16))
        else:
            V+=names(add)
            assert len(set(V))==len(V)
            u,v=pair
            r['fuse']=[V.index(u),V.index(v)]
            for ok,tgt in [(True,win),(False,lose)]:
                post=[name if x==u else x for x in V if x!=v and (ok or x!=u)]
                if ok:
                    post=[ren.get(key,{}).get(x,x) for x in post]
                r['on_success' if ok else 'on_failure']=dict(to=ids[tgt],
                    keep=[post.index(x)for x in names(nodes[tgt][0])])
        states.append(r)
    return {'states':states}

if __name__=='__main__':
    states=compile_policy()
    print(len(states['states']))
    Path('policy.json').write_text(json.dumps(states,separators=(',',':'))+'\n')
