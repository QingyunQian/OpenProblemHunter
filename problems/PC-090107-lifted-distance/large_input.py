# Generate the local graph for the two-large-sides exclusion from the pinned instance.py.
# Run with Python >=3.10 and assertions enabled.
from instance import A,G,HA,mul,edges,rows,basis
if not __debug__:
    raise ValueError('Checks require assertions')

def run():
    hx_edges, hz_edges = edges()
    hx, hz = rows(hx_edges,12), rows(hz_edges,16)
    Acol = [sum(1<<k for k,row in enumerate(HA) if row[i]=='1') for i in range(8)]
    tag = [sum(1<<(140*i+g) for i in range(8) if row[i]=='1' for g in range(20)) for row in HA]
    assert len(basis(hx+tag)) == 484 and len(basis(hz)) == 636
    assert all((a&b).bit_count()%2==0 for a in hx+tag for b in hz)
    assert all(((hx_edges[i*140][2] & 0x249) ==
             sum((Acol[i]>>z&1)<<(3*z) for z in range(4))) for i in range(8))
    # At each endpoint, columns in the i,j order are independent of the vertex.
    order = []
    for c in (7,6):
        table = [G.index(mul(G[c],x)) for x in G]
        assert sorted(table)==list(range(20))
        seen=set()
        for root in range(5):
            v=root
            for step in range(4):
                assert v not in seen
                seen.add(v)
                v=table[v]
            assert v==root
        assert len(seen)==20
        order.append(table)
    assert all(mul(G[7],a)==mul(A[i^3],G[6]) for i,a in enumerate(A))
    assert all(Acol[i^3] == int(f'{v:04b}'[::-1],2) for i,v in enumerate(Acol))
    # q -> perm[q] preserves BOTH row spaces. Verify also by full GF(2) elimination.
    perm=[140*(i^3)+20*j+order[0][u] for i in range(8) for j in range(7) for u in range(20)]
    assert sorted(perm)==list(range(1120))
    def moved(row):
        w=0
        while row:
            p=(row & -row).bit_length()-1
            w |= 1 << perm[p]
            row &= row-1
        return w
    for mat,r in ((hx,480),(hz,636)):
        assert len(basis(mat))==len(basis(mat+[moved(x) for x in mat]))==r
    assert all(len({hx_edges[20*i][j] for i in range(56)})==56 for j in [2,3])
    assert all(sorted(x[1] for x in hx_edges[20*i:20*(i+1)])==list(range(20)) for i in range(56))
    for idx,(u,v,a,b) in enumerate(hx_edges):
        label,g=divmod(idx,20)
        assert g==u and (a,b)==hx_edges[20*label][2:]
        i,j=divmod(label,7)
        assert hx_edges[(i^3)*140+j*20+order[0][u]][:2]==(order[0][u],order[1][v])
        print(u,v,a,b)
    for row in order:
        print(*row)

if __name__=='__main__': run()
