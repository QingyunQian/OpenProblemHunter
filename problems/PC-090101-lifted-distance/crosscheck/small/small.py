"""Coverage and reproduction for both sides of the small-support search."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from math import comb
from tempfile import TemporaryDirectory
import argparse
import os
import subprocess

if not __debug__:
    raise RuntimeError("Do not run with disabled assertions")

ROOT = Path(__file__).resolve().parent
N = 18
ALL = (1<<N)-1
BITS = [1<<i for i in range(N)]
INPUT = {"R":"36b387a201f5fdb6423f9b9c254be5fd7c977537a0886e5f962baee7c5ad32e3",
         "L":"1ffd9bfdd8eb223dc318de59789ef084be4c4b88eb0b73d05795aecd15c7e241"}
PLAN = "ae575418c79ea5668b40ce05b7a3a196104440492c6bd8478f16b4cc0b77b1b8"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def rotate(m):
    return sum(1<<((u+6)%N) for u in range(N) if m>>u&1)


def bits(m):
    while m:
        yield m&-m
        m &= m-1


def profiles(n, budget=36, cap=36):
    if not n:
        yield ()
        return
    for a in range(3, min(cap,budget-3*(n-1))+1):
        for p in profiles(n-1,budget-a,a):
            yield (a,)+p


def check_profile(n,p):
    x=p[4:]
    if n==5:
        assert x[0]<=7
    if n==6:
        assert x[0]<=6
    if n==7:
        if x[1]<=4:
            assert x[0]<=6
        else:
            assert x[:2]==(5,5) and x[2] in (3,4,5)
            assert sum(t>5 for t in p)<=6-x[2]
    if n==8 and x[0]>4:
        assert x[0]==5 and x[3]==3
        if x[1]==5:
            assert p==(5,)*6+(3,)*2
        else:
            assert x[1]<=4 and sum(t>5 for t in p)<=2


def plans(path):
    assert digest(path)==PLAN
    prim={}
    expanded={}
    for line in path.read_text().splitlines():
        f,r3,r4,ask,put,n,*pairs=map(int,line.split())
        assert 0<=f<=ALL and f.bit_count()==4
        assert f<rotate(f) and f<rotate(rotate(f))
        assert f not in prim and len(pairs)==n==len(set(pairs))
        assert all(0<=t<=ALL and not t&f for t in (r3,r4,ask,put,*pairs))
        assert all(t.bit_count()==2 for t in pairs)
        prim[f]=(r3,r4,ask,put,pairs)
        for _ in range(3):
            assert f not in expanded
            expanded[f]=(r3,r4,ask,put,pairs)
            f,r3,r4,ask,put=map(rotate,(f,r3,r4,ask,put))
            pairs=[rotate(t) for t in pairs]
    assert list(prim)==sorted(prim) and len(prim)==1020
    assert set(expanded)=={sum(t) for t in combinations(BITS,4)}
    return prim,expanded


def schedules(plan):
    for n in range(5,9):
        pp=list(profiles(n))
        for p in pp:check_profile(n,p)
        print("sources",n,"profiles",len(pp))
    # Reconstruct coverage of every placement, including all three rotations.
    for v in combinations(BITS,5):
        m=sum(v)
        assert sum(bool(plan[m^u][2]&u) for u in v)>=3
    needed={2:set(combinations(range(6),2)),3:set(combinations(range(6),3))}
    # A six-set has two nonfree labels. Every pair or triple of higher-
    # degree vertices must be inside one of the usable free four-sets.
    for a in combinations(BITS,6):
        m=sum(a)
        left={2:needed[2].copy(),3:needed[3].copy()}
        double=False
        for i,j in combinations(range(6),2):
            x,y=a[i],a[j]
            low3,low4,ask,put,_=plan[m^x^y]
            if ((x&put and y&ask) or (y&put and x&ask)):
                double=True
            for size,marks in [(2,low4),(3,low3)]:
                if left[size] and marks&(x|y):
                    left[size]={p for p in left[size] if i in p or j in p}
        assert double and not left[2] and not left[3]
    seven={}
    for f,(_,_,_,_,pairs) in plan.items():
        for pair in pairs:
            for z in bits(ALL^f^pair):
                a=f|pair|z
                seven[a]=seven.get(a,0)|f
    assert len(seven)==comb(N,7)
    assert all(m==v for m,v in seven.items())
    # The two-pair schedule for four low labels always includes their
    # increasing split. This test checks all labels and the insertion timing.
    inserted=set()
    found=set()
    for j in range(2,14):
        inserted.update((i,j-1) for i in range(j-1))
        for k in range(j+1,14):
            for a,b in inserted:
                found.add((a,b,j,k))
    assert found==set(combinations(range(14),4))
    print("coverage passed for all",len(plan),"rotated four-sets")


def local_check(graph):
    labels=[[] for _ in range(N)]
    columns=[[] for _ in range(N)]
    for q,(v,u,b,a,t) in enumerate(graph):
        assert 0<=u<N and 0<=v<N and 0<a<4096 and 0<b<4096 and 0<=t<256
        v1,u1,b1,a1,_=graph[18*(q//18)+(q+6)%18]
        assert (v1,u1,b1,a1)==((v+6)%18,(u+6)%18,b,a)
        labels[u].append(a)
        columns[u].append((a<<(12*u)) | (b<<(216+12*v)) | (t<<432))
    assert all(x==labels[0] and len(set(x))==len(x)==48 for x in labels)
    dp=[Counter({0:1})]+[Counter() for _ in range(7)]
    for x in labels[0]:
        for j in range(7,0,-1):
            for k,n in dp[j-1].items():
                dp[j][x^k]+=n
    assert [c[0] for c in dp]==[1,0,0,32,108,672,3808,17472]
    return columns


def inputs(paths):
    data={}
    for side,path in paths.items():
        assert digest(path)==INPUT[side]
        a=[tuple(map(int,l.split())) for l in path.read_text().splitlines()]
        assert a[0]==(18,8,1) and a[1]==tuple(range(18)) and len(a)==1730
        data[side]=a[2:]
    assert [(v,u,b,a,t) for u,v,a,b,t in data["R"]]==data["L"]
    return {side+sector:local_check(e[start:start+864])
            for side,e in data.items() for sector,start in [("X",0),("Z",864)]}


def nullity(cols,f):
    # Full syndrome plus tag. A low-pivot scan must never pivot on a tag.
    pivots={}
    for i,c in enumerate(cols):
        if f>>i&1:
            for x in c:
                while x:
                    k=x&-x
                    assert k<1<<432
                    if k not in pivots:
                        pivots[k]=x
                        break
                    x^=pivots[k]
    return 192-len(pivots)


def counts(plan):
    r3,r4,ask,put,pairs=plan
    a,b,c,d,e=32,140,672,4620,22092
    return [(0,0),(0,14*e),(14*d,14*d),
            (14*d,91*b*b + 13*c*(a*r3.bit_count()+(b-a)*r4.bit_count())+len(pairs)*c*c),
            (91*b*b+13*c*a*put.bit_count(),66*b*b+13*c*a*ask.bit_count())]


def validate(key,raw,columns,prim):
    rows=sorted(raw.decode('ascii').splitlines(),key=lambda x:int(x.split()[1]))
    assert len(rows)==len(prim)
    total=[0]*6
    for i,((f,p),line) in enumerate(zip(prim.items(),rows)):
        fields=line.split()
        assert fields[0]==key[1] and len(fields)==35
        idx,m,k,*r=map(int,fields[1:])
        assert (idx,m,k)==(i,f,nullity(columns,f)) and 0<=k<=24
        assert r[-1]==37
        for j,expected in enumerate(counts(p)):
            inserts,probes,fits,nodes,hits,passed=r[j*6:j*6+6]
            assert (inserts,probes)==expected
            assert 0<=fits<=nodes<=fits*((1<<(k+1))-1)
            assert (nodes-fits)%2==0 and hits==0
            assert (passed==0 or j==4) and 0<=passed<=probes
            for t,x in enumerate(r[j*6:j*6+6]):total[t]+=x
    data=('\n'.join(rows)+'\n').encode('ascii')
    return data, ' '.join(map(str,[key,len(rows),*total,sha256(data).hexdigest()]))


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--quick",action="store_true",help="verify coverage and free kernels only")
    ap.add_argument("--save",type=Path,help="save newly computed sector transcripts")
    ap.add_argument("--replay",type=Path,help="audit existing raw transcripts instead of recomputing")
    ap.add_argument("--sector",choices=['RX','RZ','LX','LZ'],help="run one sector")
    args=ap.parse_args()
    assert not (args.quick and args.replay)
    paths={"R":ROOT.parent/"dat","L":ROOT.parent/"left.dat"}
    with TemporaryDirectory() as wd:
        tmp=Path(wd)
        cxx=os.environ.get("CXX","g++")
        opts=[cxx,"-std=c++20","-march=native","-O3"]
        subprocess.run(opts+[str(ROOT/"cover.cpp"),"-o","cover"],cwd=tmp,check=True)
        schedule=tmp/"cover.txt"
        schedule.write_bytes(subprocess.check_output([str(tmp/"cover")],cwd=tmp))
        prim,plan=plans(schedule)
        schedules(plan)
        cols=inputs(paths)
        if args.quick:
            for key,col in cols.items():
                assert max(nullity(col,f) for f in prim)<=24
                print(key,"all four-source kernels have tag zero")
            print("Quick audit passed. Full exclusions skipped.")
            return
        if not args.replay:
            subprocess.run(opts+["-fopenmp",str(ROOT/"small.cpp"),"-o","small"],cwd=tmp,check=True)
            os.environ.setdefault("OMP_NUM_THREADS","1")
        refs=(ROOT/"totals.txt").read_text().splitlines()
        for key in ([args.sector] if args.sector else ['RX','RZ','LX','LZ']):
            if args.replay:
                raw=(args.replay/key).read_bytes()
            else:
                raw=subprocess.check_output([str(tmp/"small"),str(paths[key[0]]),key[1]],cwd=tmp)
            result,summary=validate(key,raw,cols[key],prim)
            print(summary,flush=True)
            assert summary in refs
            if args.save:
                args.save.mkdir(parents=True,exist_ok=True)
                (args.save/key).write_bytes(result)
        if args.replay:
            print("Record audit passed. Search was not rerun.")
        else:
            print("No nonzero logical through weight 36 with at most eight sources in the tested orientation(s).")


if __name__=="__main__":
    main()
