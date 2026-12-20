"""Independent edge-set replay and exact expectation for the compact policy."""
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
import json, sys
from exact import fixed, law, enumerate_quadrant

def edge(x,y):
    assert x!=y
    return (min(x,y),max(x,y))

def image(G,order):
    assert len(set(order))==len(order)
    q={x:i for i,x in enumerate(order)}
    return {edge(q[x],q[y]) for x,y in G if x in q and y in q}

def cut(G,vertex):
    return {e for e in G if vertex not in e}

def matrix_replay(rows):
    assert 0<len(rows)<=512 and rows[0]['n']==0
    N=len(rows)
    peak=0
    A=[{i:F(1)}for i in range(N)]
    pay=[F(0)]*N
    out=[set()for _ in rows]
    stop=set()
    for i,row in enumerate(rows):
        n=row['n']
        E=set(map(tuple,row['edges']))
        assert row['edges']==list(map(list,sorted(E)))
        assert all(0<=a<b<n for a,b in E)
        assert len(row['ops'])<=256
        peak=max(n,peak)
        for op,*args in row['ops']:
            if op=='B':
                E.add((n,n+1))
                pay[i]+=2
                n+=2
            elif op=='KEEP':
                keep=args[0]
                assert set(keep)<=set(range(n))
                E=image(E,keep)
                n=len(keep)
            else:
                assert op=='LC' and args[0] in range(n)
                u=args[0]
                near=sorted(a+b-u for a,b in E if u in (a,b))
                E.symmetric_difference_update(combinations(near,2))
            peak=max(n,peak)
        if 'output' in row:
            order=row['output']
            assert sorted(order)==list(range(n)) and n==16
            expected={(x,y)for x,y in combinations(range(16),2)
                      if abs(x//4-y//4)+abs(x%4-y%4)==1}
            assert image(E,order)==expected
            stop.add(i)
            continue
        u,v=row['fuse']
        assert 0<=u<n and 0<=v<n and u!=v
        for win in (0,1):
            # Identify vertices modulo two or erase both.
            G=set()
            for a,b in E:
                if not win and ({a,b}&{u,v}):
                    continue
                x,y=(u if k==v else k for k in (a,b))
                if x!=y:
                    G.symmetric_difference_update([edge(x,y)])
            order=[a for a in range(n) if a!=v and (win or a!=u)]
            link=row['on_success' if win else 'on_failure']
            j=link['to']
            assert 0<=j<N and set(link['keep'])<=set(range(len(order)))
            chosen=[order[t] for t in link['keep']]
            assert len(chosen)==rows[j]['n']
            assert image(G,chosen)==set(map(tuple,rows[j]['edges']))
            out[i].add(j)
            A[i][j]=A[i].get(j,F(0))-F(1,2)
    can=stop.copy()
    seen={0}
    for _ in range(N):
        can|={i for i,e in enumerate(out) if e&can}
        seen|={j for i in seen for j in out[i]}
    assert peak<=80 and len(can)==len(seen)==N
    # Solve by sparse reverse elimination, eliminating the last state first.
    for j in reversed(range(N)):
        q=A[j][j]
        assert q
        for i in range(j):
            if j not in A[i]:continue
            mult=A[i].pop(j)/q
            pay[i]-=mult*pay[j]
            for k,v in A[j].items():
                if k!=j:A[i][k]=A[i].get(k,F(0))-mult*v
    print('states, fusion branches, peak',N,2*(N-len(stop)),peak)
    return pay[0]/A[0][0]

def joins():
    # Check all possible pairs of accepted rows. Outer budgets range from
    # 3 to 6. Both d ports of a row have the same remaining budget h.
    # A graph uses basis vertices 0..15 and disjoint leaf labels above 15.
    options=[(l,r,h) for l in range(3,7) for r in range(l,7) for h in range(2,7)]
    def leaf(a,t):return 16+8*a+t
    target={(i,j) for i,j in combinations(range(16),2)
             if abs(i//4-j//4)+abs(i%4-j%4)==1}
    count=0
    for a,b,h in options:
        for c,d,k in options:
            budgets={4:a,7:b,5:h,6:h,8:c,11:d,9:k,10:k}
            cross=[(4,8),(5,9),(6,10),(7,11)]
            E=target-set(cross)
            E.update((v,leaf(v,t))for v,n in budgets.items()for t in range(n))
            for u,v in cross:
                expected=E|{(u,v)}
                expected={e for e in expected if e[1]<16 or e[0] not in (u,v)}
                for t in range(min(budgets[u],budgets[v])):
                    x,y=leaf(u,t),leaf(v,t)
                    assert (u,x) in E and (v,y) in E
                    E=cut(cut(E,x),y)
                    # Success, local complementation at x and removal.
                    win=E|{(u,x),(v,x)}
                    adj=[i for i,j in win if j==x]
                    assert len(adj)==2
                    win.symmetric_difference_update([edge(*adj)])
                    win=cut(win,x)
                    win={e for e in win if e[1]<16 or e[0] not in (u,v)}
                    assert win==expected
                    count+=1
                E=expected
            assert E==target
    print('adaptive row pairs, individual successful link positions',len(options)**2,count)

if __name__=='__main__':
    if not __debug__:sys.exit('Enable assertions')
    path=Path('policy.json')
    assert path.stat().st_size<=4*1024**2
    rows=json.loads(path.read_text())['states']
    if len(sys.argv)>1:
        assert sys.argv[1]=='--negative'
        rows[-1]['ops']=rows[-1]['ops'][-1:]
    answer=matrix_replay(rows)
    print('compact exact',answer,float(answer))
    assert answer==fixed()
    enumerate_quadrant()
    joins()
    assert law()==F(1026722403316075069440,268951197382162549)
    print('PASS')
