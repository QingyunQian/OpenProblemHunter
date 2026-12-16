"""PC-90101. Independent kernel audit and replay of the nine-source search."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT=Path(__file__).resolve().parent
MODES=['RX','RZ','LX','LZ']

def rot(f):
    return (f << 6 & 262143) | (f >> 12)

def columns(data,sector):
    first=2 if sector=="X" else 866
    cols=[[] for v in range(18)]
    for u,v,a,b,t in data[first:first+864]:
        cols[v].append((a << (12*u)) | (b << (216+12*v)) | (t << 432))
    assert all(len(c)==48 for c in cols)
    return cols

def audit(cols,masks):
    # Eliminate all physical columns directly. Take the lowest, not highest, pivot.
    for f in masks:
        pivots={}
        tag=0
        for v in range(18):
            if f>>v&1:
                for r in cols[v]:
                    while r:
                        k=r&-r
                        if k>=1<<432:
                            tag|=r>>432
                            break
                        if k not in pivots:
                            pivots[k]=r
                            break
                        r^=pivots[k]
        yield 240-len(pivots),tag

def control(exe,raw,wd):
    # Alter only one tag in memory. The XOR of the three stabilizer rows
    # then tests as nontrivial in this *artificial* instance.
    support=set()
    for j in [417,369,405]:
        v,k=divmod(j,12)
        support^={q for q,(u,w,a,b,t) in enumerate(raw[866:]) if w==v-18 and b>>k&1}
    assert len(support)==36 and 357 in support
    assert len({raw[q+2][1] for q in support})==9
    copy=[list(r) for r in raw]
    copy[357+2][4]^=1
    tmp=wd/"artificial"
    tmp.write_text(''.join(' '.join(map(str,r))+'\n' for r in copy))
    vals=list(map(int,subprocess.check_output([exe,tmp,'X','1278','1279']).split()))
    assert vals[:4]==[1278,8486,12,0] and vals[8]>0 and len(vals)==29
    picks=vals[11:]
    qpos=[[] for _ in range(18)]
    for q,(u,v,a,b,t) in enumerate(copy[2:866]):
        qpos[v].append(q)
    physical={q for v,row in enumerate(qpos) for j,q in enumerate(row) if picks[v]>>j&1}
    assert len(physical)==vals[9]<=36 and 357 in physical
    acc=0
    for q in physical:
        u,v,a,b,t=copy[q+2]
        acc^=(a << (12*u)) | (b << (216+12*v)) | (t << 432)
    assert acc==1<<432
    print("Artificial control detected and reconstructed, minimum returned weight",vals[9],flush=True)

def check(mode,raw,masks,dims):
    rows=raw.decode("ascii").splitlines()
    assert len(rows)==len(masks)==len(dims)==2856
    # Reconstruct the order, including the same value on all three rotations.
    priority={}
    for f,(d,t) in zip(masks,dims):
        for v in (f,rot(f),rot(rot(f))):
            priority[v]=((100 if t else 36)-d,f)
    assert len(priority)==8568
    counts=[0]*5
    skips=0
    for i,(f,(d,t),line) in enumerate(zip(masks,dims,rows)):
        expect=any(sum(priority[(f^(1<<u))|(1<<v)]>=priority[f]
                       for v in range(18) if not f>>v&1)>=4
                   for u in range(18) if f>>u&1)
        a=line.split()
        assert list(map(int,a[:2]))==[i,f]
        if not expect:
            assert a[2:]==["skip"]
            skips+=1
            continue
        d1,t1,put,ask,fit,total,hits,best,leaves=map(int,a[2:])
        assert (d,t)==(d1,t1) and (hits,best)==(0,37)
        assert 0<put<=1078000 and 0<ask<=1078000
        assert 0<=leaves<=total==fit*(1<<d)
        for j,x in enumerate([put,ask,fit,total,leaves]):
            counts[j]+=x
    return ' '.join(map(str,[mode,len(rows),skips,*counts,0,sha256(raw).hexdigest()]))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    ap.add_argument("--mode",choices=MODES)
    ap.add_argument("--records",type=Path,help="audit local RX, RZ, LX and LZ files instead of replaying")
    ap.add_argument("--save",type=Path)
    args=ap.parse_args()
    masks=[i for i in range(1<<18) if i.bit_count()==5 and i==min(i,rot(i),rot(rot(i)))]
    assert len(masks)==2856
    with TemporaryDirectory() as temp:
        wd=Path(temp)
        exe=wd/"nine"
        subprocess.run([os.environ.get("CXX","g++"),"-O3","-march=native","-std=c++20",
                        ROOT/"nine.cpp","-o",exe],check=True)
        def read(p):
            return [tuple(map(int,r.split())) for r in p.read_bytes().splitlines()]
        control(exe,read(ROOT.parent/"dat"),wd)
        for mode in ([args.mode] if args.mode else MODES):
            data=ROOT.parent/("dat" if mode[0]=="R" else "left.dat")
            dims=list(audit(columns(read(data),mode[1]),masks))
            assert min(d for d,t in dims)>=0 and max(d for d,t in dims)<=36
            if args.quick:
                print(mode,"five-source kernels audited",len(dims),flush=True)
                continue
            if args.records:
                raw=(args.records/mode).read_bytes()
            else:
                raw=subprocess.check_output([exe,data,mode[1]])
            summary=check(mode,raw,masks,dims)
            print(summary,flush=True)
            assert summary in (ROOT/"totals.txt").read_text().splitlines()
            if args.save:
                args.save.mkdir(parents=True,exist_ok=True)
                (args.save/mode).write_bytes(raw)
if __name__=="__main__":
    main()
