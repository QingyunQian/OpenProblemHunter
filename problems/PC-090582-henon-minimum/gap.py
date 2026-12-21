"""Independent finite-period addendum. Run next to verify.py."""
from verify import N, T, F, root, potential, graph, region, floor, ceil
from math import isqrt
U = 10**10  # coordinate units


def sift(box, known, counts):
    # Each closed interval [l,h] represents [l/U,h/U].
    counts[0] += 1
    n = len(box)
    for _ in range(12):
        if 100000*sum(l for l,h in box) > n*T*U:
            return
        for i,(l,h) in enumerate(box):
            a,b = box[i-1]
            c,d = box[(i+1)%n]
            # 14 x_i^2 = 10 + 3 x_prev - 10 x_next.
            lo = (10*U+3*a-10*d)*U
            hi = (10*U+3*b-10*c)*U
            if hi < 0:
                return
            r = 1 + isqrt(hi//14)  # real upper endpoint, rounded out
            t = isqrt(max(0,lo)//14)
            l,h = max(l,-r),min(h,r)
            if l > -t:
                l = max(l,t)
            if h < t:
                h = min(h,-t)
            if l > h:
                return
            box[i] = l,h
            z = 0 if l<=0<=h else min(l*l,h*h)
            c = max(c,U+(3*U*a-14*max(l*l,h*h))//(10*U))
            d = min(d,U-((14*z-3*U*b)//(10*U)))
            if c > d:
                return
            box[(i+1)%n] = c,d
        for centers in known:
            if all(y-U//50 <= l <= h <= y+U//50 for (l,h),y in zip(box,centers)):
                counts[1] += 1
                return
    i = max(range(n),key=lambda j:box[j][1]-box[j][0])
    l,h = box[i]
    assert h-l > 1, (n,box)
    m = (l+h)//2
    for half in [(l,m),(m,h)]:
        child = box.copy()
        child[i] = half
        sift(child,known,counts)


def gap(cells, E):
    x = [i for i,j in cells]
    D = [i < -5*N//4 for i in x]
    potential(len(x), [(i,j,100000*x[i]-T*N-1)
                       for i,j in E if not D[i] and not D[j]])
    # Exact layered shortest paths. Capped sums are lower bounds even
    # at unreachable vertices. A value of 10^6 exceeds any finite cost.
    start = [0 if a else 10**6 for a in D]
    f = [start]
    b = [start]
    for _ in range(30):
        lo = [10**6]*len(x)
        hi = lo.copy()
        for i,j in E:
            lo[j] = min(lo[j],f[-1][i]+x[i])
            hi[i] = min(hi[i],b[-1][j]+x[i])
        f.append(lo)
        b.append(hi)
    centers = {}
    for n in (8,16,24,25):
        center,_ = root(n)
        centers[n] = center
        assert (sum(center)/n + F(1,10**19))*100000 < T
    extra,_ = root(24,True)
    assert (sum(centers[8])/8 + F(1,10**17) < sum(extra)/24 < sum(centers[25])/25 - F(1,10**17))
    for n in range(1,31):
        box = []
        for j in range(n):
            L = [k for k,v,w in zip(x,f[j],b[n-j]) if 100000*(v+w)<=T*N*n]
            if not L:
                break
            box.append((min(L)*U//N, -((-(max(L)+1)*U)//N)))
        if len(box)<n:
            continue
        known = []
        if n in (8,16,24,25):
            center = centers[n]
            for i in range(n):
                known.append([y*U for y in center[i:]+center[:i]])
        if n == 24:
            for i in range(n):
                known.append([y*U for y in extra[i:]+extra[:i]])
        counts = [0,0]
        sift(box,known,counts)
        print('length, boxes, isolated leaves',n,*counts)
    delta = sum(extra)/24 - sum(centers[8])/8
    err = F(2,10**19)
    print("gap x 10^18 in",floor((delta-err)*10**18), ceil((delta+err)*10**18))
    print('threshold through period 30: PASS')


if __name__ == '__main__':
    region()
    gap(*graph())
