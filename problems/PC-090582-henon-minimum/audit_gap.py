"""Use a second mesh and secant bounds instead of square roots."""
from verify import root, F, T
from audit import K, E, n as grid
P = 10**12
assert grid == 400
def split(L,targets,hist):
    n=len(L)
    hist[0]+=1
    for sweep in range(20):
        for i in range(n):
            # [l,h] endpoints are on a 1/P grid. Real solutions
            # satisfy 14 t_i^2 = P(10P+3 t_prev-10 t_next).
            l,h=L[i]
            a,b=L[i-1]
            c,d=L[(i+1)%n]
            low=P*(10*P+3*a-10*d)
            high=P*(10*P+3*b-10*c)
            if 14*max(l*l,h*h)<low or (l*h>0 and 14*min(l*l,h*h)>high):
                return
            if l*h>0:
                # Exact expression t=m+(t^2-m^2)/(t+m).
                m=(l+h)//2
                quot=[((r-14*m*m),14*(s+m)) for r in [low,high] for s in [l,h]]
                u=max(l,m+min(r//s for r,s in quot))
                v=min(h,m-min((-r)//s for r,s in quot))
                if u>v:
                    return
                L[i]=(u,v)
        if sum(l for l,h in L)*100000>P*n*T:
            return
        for y in targets:
            if all(r-P//50<=l and h<=r+P//50 for r,(l,h) in zip(y,L)):
                hist[1]+=1
                return
    w,i=max((h-l,i) for i,(l,h) in enumerate(L))
    assert w>1
    l,h=L[i]
    k=l+w//2
    for r in [(l,k),(k,h)]:
        split(L[:i]+[r]+L[i+1:],targets,hist)

def test():
    seeds = {i:[root(i)[0]] for i in [8,16,24,25]}
    seeds[24].append(root(24,True)[0])
    # First show the minimum first index must be below -1.24 times grid.
    D={p for p in K if 100*p[0]<-124*grid}
    w={p:0 for p in K}
    E0=[(p,q) for p,q in E if p not in D and q not in D]
    for _ in range(80):
        for p,q in E0:
            w[p]=max(w[p],w[q]+grid*T-100000*p[0]+1)
    assert all(w[p]+100000*p[0]-T*grid>w[q] for p,q in E0)
    # Paths from each of two bins separately, starting at a minimum first index.
    for left,right in [(-140,-127),(-127,-124)]:
        A={p for p in D if left*grid<=100*p[0]<right*grid}
        keep=[(p,q) for p,q in E if 100*min(p[0],q[0])>=left*grid]
        f=[dict.fromkeys(A,0)]
        b=[f[0]]
        for _ in range(30):
            fw,bw={},{}
            for p,q in keep:
                if p in f[-1]:
                    fw[q]=min(fw.get(q,10**8),f[-1][p]+p[0])
                if q in b[-1]:
                    bw[p]=min(bw.get(p,10**8),b[-1][q]+p[0])
            f.append(fw)
            b.append(bw)
        for n in range(1,31):
            if not any(p in A and v*100000<=T*n*grid for p,v in f[n].items()):
                continue
            L=[]
            for i in range(n):
                coords=[p[0] for p,r in f[i].items() if p in b[n-i] and
                        100000*(r+b[n-i][p])<=n*grid*T]
                L.append((P*min(coords)//grid,P*(max(coords)+1)//grid))
            assert P%grid==0
            targets=[[P*r for r in z[i:]+z[:i]] for z in seeds.get(n,[]) for i in range(n)]
            hist=[0,0]
            split(L,targets,hist)
            print('second mesh',left,n,*hist)
    print('secant check passed')

if __name__=='__main__':
    test()
