"""All depth-three cubic skeletons, through second layer, including triangles."""
from itertools import combinations, permutations, product
def image(s,p):return tuple(sorted(tuple(sorted(p[i]for i in e))for e in s))
def normalized(s):return tuple(sorted(s))
def skels():
    for t in [0,1,2]:
        # common branches first
        roots=[(0,1)]*t+[(0,)]*(2-t)+[(1,)]*(2-t)
        n=len(roots)
        pairs=list(combinations(range(n),2))
        autos=[p for p in permutations(range(n)) if all(roots[p[i]]==roots[i] for i in range(n)) or all(roots[p[i]]==tuple(sorted(1-j for j in roots[i]))for i in range(n))]
        for j in range(len(pairs)+1):
            for cr in combinations(pairs,j):
                if any(image(cr,p)<cr for p in autos):continue
                stab=[p for p in autos if image(cr,p)==cr]
                caps=[3-len(roots[i])-sum(i in e for e in cr)for i in range(n)]
                if min(caps)<0:continue
                options=pairs+list(combinations(range(n),3))
                def fill(i,c,w):
                    v=normalized(w+tuple((a,)for a,j in enumerate(c)for k in range(j)))
                    if not any(image(v,p)<v for p in stab):
                        group=set()
                        for p in stab:
                            if image(v,p)!=v:continue
                            for u in product(*[[j for j,y in enumerate(v)if tuple(sorted(p[a]for a in q))==y]for q in v]):
                                if len(set(u))==len(v):group.add(u)
                        yield roots,cr,v,sorted(group)
                    for k in range(i,len(options)):
                        e=options[k]
                        if min(c[a]for a in e)>0:yield from fill(k,[z-(a in e)for a,z in enumerate(c)],w+(e,))
                yield from fill(0,caps,())
def mask(e):return sum(1<<i for i in e)
if __name__=='__main__':
    import sys
    for i,(roots,cr,v,group) in enumerate(skels()):
        print(i,len(roots),len(cr),len(v),len(group),*map(mask,roots),*map(mask,cr),*map(mask,v),*(a for p in group for a in p))
        print(i,roots,cr,v,len(group),file=sys.stderr)
