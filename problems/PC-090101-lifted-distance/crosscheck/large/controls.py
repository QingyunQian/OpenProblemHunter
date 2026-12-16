"""Exercise both ten-source solvers by changing one tag on a weight-34 stabilizer."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
from os import environ
from hashlib import sha256
from replay import need, shift, reps, BASE, DAT_HASH

def fixture(raw, mode):
    # Choose one local combination of stabilizer rows at a time.
    offset, opposite = (2, 866) if mode[0] == "X" else (866, 2)
    side = int(mode[1] == "R")
    src = [raw[offset+i][side] for i in range(864)]
    groups = {3: [], 4: []}
    for col in range(2):
        for v in range(18):
            incident = [q for q in range(864) if raw[opposite+q][col] == v]
            for i in range(1,16):
                for j in range(3):
                    k = sum((i>>a & 1) << (3*a+j) for a in range(4))
                    row = {q for q in incident if (raw[opposite+q][2+col] & k).bit_count() & 1}
                    d = Counter(src[q] for q in row)
                    if len(row)==12 and len(d) in groups and len(set(d.values())) == 1:
                        groups[len(d)].append((set(d), row))
    # Two overlapping rows on respectively 4 and 3 sources, then a disjoint row on 4.
    for left,a in groups[4]:
        for right,b in groups[3]:
            if len(left & right)!=1 or len(a & b)!=1:
                continue
            for extra,c in groups[4]:
                if extra & (left | right):
                    continue
                support = a ^ b ^ c
                d = Counter(src[q] for q in support)
                need(sorted(d.values()) == [3]*7+[4,4,5])
                low = sorted(u for u in d if d[u]==3)
                hi = {u for u in d if d[u]>3}
                # For the five-high program use mode zero. Both restricted slots
                # must have weight four, and the two extra triangles are unrestricted.
                for padding in combinations(low,2):
                    free = hi.union(padding)
                    if not all(d[u]==4 for u in sorted(free)[3:]):
                        continue
                    five = sum(1 << u for u in free)
                    if five > min(shift(five),shift(shift(five))):
                        continue
                    for u in low:
                        four = sum(1 << t for t in hi.union({u}))
                        if four <= min(shift(four),shift(shift(four))):
                            return offset,min(support),reps(4).index(four),2*reps(5).index(five),support
    raise RuntimeError("fixture not found")

def syndrome(raw, offset, support):
    syn=tag=0
    for q in support:
        u,v,a,b,t=raw[offset+q]
        syn ^= (a << (12*u)) | (b << (216+12*v))
        tag ^= t
    return syn,tag

def main():
    ap=ArgumentParser()
    ap.add_argument("--dat",type=Path,default=BASE.parent/"dat")
    args=ap.parse_args()
    need(sha256(args.dat.read_bytes()).hexdigest()==DAT_HASH)
    raw=[list(map(int,l.split())) for l in args.dat.read_text().splitlines()]
    with TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        exes=[tmp/"ten_regular",tmp/"ten_five"]
        for exe in exes:
            run([environ.get("CXX","g++"),"-std=c++20","-O3","-march=native","-fopenmp",
                 BASE/(exe.name+".cpp"),"-o",exe],check=True)
        for mode in ["XL","XR","ZL","ZR"]:
            offset,q,i,j,support=fixture(raw,mode)
            need(len(support)==34 and syndrome(raw,offset,support)==(0,0))
            tag=raw[offset+q]
            tag[-1] ^= 1
            need(syndrome(raw,offset,support)==(0,1))
            path=tmp/"test.dat"
            path.write_text("".join(" ".join(map(str,r))+"\n" for r in raw))
            for exe,k in zip(exes,[i,j]):
                out=run([exe,path,mode,str(k),str(k+1)],check=True,capture_output=True,
                        env=dict(environ,OMP_NUM_THREADS="1"))
                ident,*row=out.stdout.decode().split()
                need(ident==mode and int(row[0])==k)
                hit=int(row[7])
                best=int(row[9])
                word=list(map(int,row[10:]))
                need(hit>0 and 0<best<=34 and len(word)==len(set(word))==best)
                need(q in word and all(0<=x<864 for x in word))
                need(syndrome(raw,offset,word)==(0,1))
                print(mode,exe.name,"system",k,"tag modified at",q,"detected weight",best)
            tag[-1] ^= 1

if __name__=="__main__":
    main()
