"""Rebuild CSS checks, test both claims and replay every lower-bound system."""
import argparse
import base64
import zlib
from hashlib import sha256
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT=Path(__file__).resolve().parent
data=runpy.run_path(str(ROOT/"instance.py"))
audit=runpy.run_path(str(ROOT/"coverage.py"))


def validate(text,sec,dims):
    lines=text.splitlines()
    assert len(lines)==len(audit["FREE"])==len(dims)==1020
    totals=[[0]*6 for _ in range(7)]
    for i,(line,f,dim) in enumerate(zip(lines,audit["FREE"],dims)):
        fields=line.split()
        assert len(fields)==47 and fields[0]==sec
        assert tuple(map(int,fields[1:4]))==(i,f,dim)
        assert int(fields[-1])==33  # sentinel, no word through 32
        rest=list(map(int,fields[4:46]))
        for j,pair in enumerate(audit["expected"](f)):
            vals=rest[6*j:6*(j+1)]
            puts,probes,matches,visits,hits,boundary=vals
            assert pair==(puts,probes)
            assert visits==matches*(1<<dim) and matches>=0
            assert hits==boundary==0
            for k,v in enumerate(vals):
                totals[j][k]+=v
    print(sec,"systems",len(lines),"SHA-256",sha256(text.encode('ascii')).hexdigest())
    print("occupied inserts probes families assignments hits-through-32 hits-at-33")
    for j,v in enumerate(totals,4):
        print(j,*v)
    print(sec,"total",*(sum(col) for col in zip(*totals)),flush=True)


def check_witness(support,hx,hz):
    assert len(support)==38 and support==sorted(set(support))
    assert 0<=support[0] and support[-1]<864
    v=sum(1<<q for q in support)
    assert v.bit_count()==38 and all((v&r).bit_count()%2==0 for r in hx)
    assert len(data["basis"](hz+[v]))==429


def main():
    ap=argparse.ArgumentParser()
    group=ap.add_mutually_exclusive_group()
    group.add_argument("--records",action="store_true",help="audit both archived transcripts without rerunning their search")
    group.add_argument("--quick",action="store_true",help="only check witness, parity and matrix/coverage invariants")
    ap.add_argument("--save",type=Path,help="write freshly computed raw search records to this directory")
    args=ap.parse_args()
    with TemporaryDirectory() as temp:
        tmp=Path(temp)
        graph=tmp/"graph.txt"
        edges=data["build"](7,graph)
        assert sha256(graph.read_bytes()).hexdigest()=="36b387a201f5fdb6423f9b9c254be5fd7c977537a0886e5f962baee7c5ad32e3"
        hx,hz=audit["direct"](data,7)
        assert list(map(data["rows"],edges))==[hx,hz]
        for h in (hx,hz):
            basis=data["basis"](h)
            assert len(basis)==428 and not data["reduce_row"]((1<<864)-1,basis)
        print("CSS and all-ones tests passed. Both distances even.")
        support=list(map(int,(ROOT/"witness.txt").read_text().split()))
        check_witness(support,hx,hz)
        print("Z support weight 38. H_X syndrome zero. H_Z rank 428 -> 429.")
        separator=list(map(int,(ROOT/"separator.txt").read_text().split()))
        assert len(separator)==54 and separator==sorted(set(separator))
        assert 0<=separator[0]<=separator[-1]<864
        assert set(separator)&set(support)=={468}
        vector=sum(1<<q for q in separator)
        assert all((vector&r).bit_count()%2==0 for r in hz)
        print("Independent separation test. H_Z syndrome zero, unique overlap at index 468.")
        for bad in (support[:-1],support[:-1]+[support[0]],support[1:]+[864],[0]+support[1:]):
            try:
                check_witness(bad,hx,hz)
            except AssertionError:
                continue
            raise RuntimeError("accepted a damaged witness")
        print("four malformed or incorrect supports rejected")
        for side in edges:
            for q,(u,v,a,b) in enumerate(side):
                assert side[q//18*18+(q+6)%18]==((u+6)%18,(v+6)%18,a,b)
        print("simultaneous order-three translation verified")
        audit["schedules"]()
        exe=tmp/"search"
        if not (args.quick or args.records):
            os.environ.setdefault("OMP_NUM_THREADS","2")
            os.environ["OMP_DYNAMIC"]="false"
            subprocess.run([os.environ.get("CXX","g++"),"-std=c++20","-O3","-march=native",
                            "-fopenmp","-Wall","-Wextra",str(ROOT/"verify.cpp"),"-o",str(exe)],
                           cwd=tmp,check=True)
        for sec,dims in audit["dimensions"](graph):
            if args.quick:
                continue
            data64=(ROOT/"trace"/(sec+".zlib.b64")).read_bytes()
            archived=zlib.decompress(base64.b64decode(data64,validate=False)).decode("ascii")
            if args.records:
                fresh=archived
            else:
                fresh=subprocess.check_output([str(exe),str(graph),sec],cwd=tmp,text=True)
                assert fresh==archived
            validate(fresh,sec,dims)
            if args.save:
                args.save.mkdir(exist_ok=True,parents=True)
                (args.save/(sec+".txt")).write_text(fresh)
        if args.quick:
            print("PASS upper bound d <= 38. Complete lower search skipped.")
        elif args.records:
            print("PASS both transcript audits. C++ searches skipped.")
        else:
            print("PASS PC-90101 34 <= d <= 38, d even",file=sys.stderr)


if __name__=="__main__":
    main()
