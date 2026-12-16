"""Offline reproduction of cases 5 and 6, PC-90105 and PC-90106."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT=Path(__file__).resolve().parent
data=runpy.run_path(str(ROOT/"instance.py"))
cover=runpy.run_path(str(ROOT/"coverage.py"))
MASKS=cover["FREE"]
GRAPH={5:"72dab91995dc1f27114d83173d57798e8562650b7462a686abb75b1f330d6080",
       6:"3ba1da7b35dc18da2fadf29a2269bfe0252d52520de785975ea1515a3f1fdf5f"}
# 33 means only the lower exclusion through 31 is used.
MINIMUM={"5X":33, "5Z":31, "6X":32, "6Z":32}
DIGEST={'5X': '4f807c814f2503df26838031c3b77035a0a6e498be90ab0118ad402d55860b30', '5Z': 'fd38f5482e427813976bd2c31f8215f281ab64220fc6447465b91b74086e67c1', '6X': '43db5b5bd6f7f98d1675b5e9ad2d0aa9903412dcef50dd3afcfb512208ee8950', '6Z': '875b9a8bab41a38451f4e0839efb4b644f3ae57ea2f8014f578dd9fdaba1ac6f'}


def validate(text,case,sec,dims,raw,check_digest=True):
    key=str(case)+sec
    lines=text.splitlines()
    assert len(lines)==len(MASKS)==len(dims)==3060
    check,stab=raw[::-1] if sec=="X" else raw
    basis=data["basis"](stab)
    result=33
    example=[]
    totals=[[0]*6 for _ in range(7)]
    supports=0
    for i,(line,mask,dim) in enumerate(zip(lines,MASKS,dims)):
        fields=line.split()
        assert len(fields)>=47 and fields[0]==sec
        assert tuple(map(int,fields[1:4]))==(i,mask,dim)
        rest=list(map(int,fields[4:46]))
        through=boundary=0
        for s,(p,q) in enumerate(cover["expected"](mask),4):
            vals=rest[6*(s-4):6*(s-3)]
            puts,probes,matches,visits,hits,next_weight=vals
            assert (p,q)==(puts,probes)
            assert visits==matches*(1<<dim) and matches>=0
            assert hits>=0 and next_weight>=0 and hits+next_weight<=visits
            through+=hits
            boundary+=next_weight
            for k,v in enumerate(vals):
                totals[s-4][k]+=v
        best=int(fields[46])
        positions=list(map(int,fields[47:]))
        assert MINIMUM[key]<=best<=33
        assert (best<=31)==bool(through)
        assert (best<=32)==bool(through+boundary)
        if best==33:
            assert not positions
            continue
        assert len(positions)==best and positions==sorted(set(positions))
        assert 0<=positions[0]<=positions[-1]<864
        word=sum(1<<v for v in positions)
        assert all((word&r).bit_count()%2==0 for r in check)
        assert data["reduce_row"](word,basis)
        supports+=1
        if best<result:
            result=best
            example=positions
    assert result==MINIMUM[key]
    if check_digest:
        assert sha256(text.encode("ascii")).hexdigest()==DIGEST[key]
    if example:
        word=sum(1<<v for v in example)
        assert len(data["basis"](stab+[word]))==len(basis)+1
        print(key,"example",*example)
    print(key,"checked",len(lines),"systems and",supports,"reported supports")
    for s,v in enumerate(totals,4):
        print(key,s,*v)
    print(key,"total",*(sum(col) for col in zip(*totals)),flush=True)
    return result


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--quick",action="store_true",help="audit data and coverage without C++ replay")
    ap.add_argument("--case",type=int,choices=(5,6),help="select one case")
    args=ap.parse_args()
    cover["schedules"]()
    with TemporaryDirectory() as temp:
        tmp=Path(temp)
        exe=tmp/"search"
        if not args.quick:
            os.environ.setdefault("OMP_NUM_THREADS","2")
            os.environ["OMP_DYNAMIC"]="false"
            subprocess.run([os.environ.get("CXX","g++"),"-std=c++20","-O3","-march=native",
                            "-fopenmp","-Wall","-Wextra",str(ROOT/"verify.cpp"),"-o",str(exe)],
                           cwd=tmp,check=True)
        for case in [args.case] if args.case else [5,6]:
            graph=tmp/"graph.txt"
            edges=data["build"](case,graph)
            assert sha256(graph.read_bytes()).hexdigest()==GRAPH[case]
            raw=cover["direct"](data,case)
            assert list(map(data["rows"],edges))==raw
            assert all(len(data["basis"](mat))=={5:428,6:424}[case] for mat in raw)
            res=[]
            for sec,dims in cover["dimensions"](graph):
                text=(ROOT/f"{case}{sec}.txt").read_text()
                res.append(validate(text,case,sec,dims,raw))
                if not args.quick:
                    fresh=subprocess.check_output([str(exe),str(graph),sec],cwd=tmp,text=True)
                    assert fresh==text
            assert res=={5:[33,31],6:[32,32]}[case]
            if args.quick:
                print("Case",case,"record audit passed. C++ searches were skipped.")
            elif case==5:
                print("PASS PC-90105 d_X >= 32, d_Z = d = 31")
            else:
                print("PASS PC-90106 d_X = d_Z = d = 32")


if __name__=="__main__":
    main()
