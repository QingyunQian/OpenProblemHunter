"""Reproduce the fixed PC-90082 exclusion. The quick audit never claims a new search."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path(__file__).resolve().parent
coverage = runpy.run_path(str(ROOT/"coverage.py"))
MASKS = coverage["FREE"]
FINGERPRINT = {'X': '87cef299baa579da0cfee087dd513d72000acbd413db8ed5be67bee12a6eb0d3', 'Z': 'a6d1aab9bfe2d5bda1847544b7072f0e6429235a704f768405fa722e1f71d1d1'}


def check(text, sector, dims, witness):
    data = text.splitlines()
    assert len(data)==len(MASKS)==len(dims)==3060
    totals = [[0]*6 for _ in range(7)]
    found = 0
    for i,(line,mask,dim) in enumerate(zip(data,MASKS,dims)):
        fields = line.split()
        assert len(fields)==46 and fields[0]==sector
        assert tuple(map(int,fields[1:4]))==(i,mask,dim)
        tail = list(map(int,fields[4:]))
        for s,(puts,queries) in enumerate(coverage["expected"](mask),4):
            start = (s-4)*6
            p,q,matches,visits,hits,next_weight = tail[start:start+6]
            assert (p,q)==(puts,queries)
            assert hits==0 and 0<=next_weight<=visits and 0<=matches<=visits
            assert visits==matches*(1<<dim)
            if mask==witness and s==7:
                assert next_weight>0
                found+=1
            if sector=="Z" and mask==65698 and s==6:
                assert next_weight==1
                found+=1
            for j in range(6):
                totals[s-4][j]+=tail[start+j]
    assert found==1
    assert sha256(text.encode("ascii")).hexdigest()==FINGERPRINT[sector]
    print(sector,"checked 3060 systems")
    for s,row in enumerate(totals,4):
        print(sector,s,*row)
    print(sector,"total",*(sum(col) for col in zip(*totals)),flush=True)


def run():
    ap = argparse.ArgumentParser()
    options = ap.add_mutually_exclusive_group()
    options.add_argument("--quick", action="store_true",
                         help="audit input, coverage and transcripts without redoing the search")
    options.add_argument("--only", choices=["X","Z"],help="recompute one sector")
    args = ap.parse_args()
    with TemporaryDirectory() as temp:
        work = Path(temp)
        graph = work/"graph.txt"
        compiler = os.environ.get("CXX","g++")
        os.environ.setdefault("OMP_NUM_THREADS","2")
        os.environ["OMP_DYNAMIC"]="false"
        instance = runpy.run_path(str(ROOT/"instance.py"))
        instance["generate"](graph)
        z = runpy.run_path(str(ROOT/"recover_z.py"))["recover"](graph)
        assert z==list(map(int,(ROOT/"z_support.txt").read_text().split()))
        assert len(z)==len(set(z))==32 and min(z)>=0 and max(z)<648
        v = sum(1<<q for q in z)
        hx,hz = map(instance["matrix"],"xz")
        assert all((v&r).bit_count()%2==0 for r in hx)
        assert len(instance["basis"](hz+[v]))==320
        print("Recovered Z support has weight 32, zero X syndrome and augmented Z rank 320.")
        coverage["schedules"]()
        inputs = list(coverage["check_graph"](graph))
        assert [sec for sec,_,_ in inputs]==["X","Z"]
        for sec,dims,witness in inputs:
            check((ROOT/(sec+".txt")).read_text(),sec,dims,witness)
        if args.quick:
            print("Recorded-data audit passed. Neither C++ exclusion was rerun.")
            return
        exe = work/"search"
        subprocess.run([compiler,"-std=c++20","-O3","-march=native","-fopenmp",
                        "-Wall","-Wextra",str(ROOT/"verify.cpp"),"-o",str(exe)],
                       cwd=work,check=True)
        for sec,dims,witness in inputs:
            if args.only and args.only!=sec:
                continue
            data = subprocess.check_output([str(exe),str(graph),sec],cwd=work,text=True)
            assert data==(ROOT/(sec+".txt")).read_text()
            check(data,sec,dims,witness)
        if args.only:
            print("Reproduced one exclusion through 31 in sector",args.only)
        else:
            print("PASS d_X = d_Z = d = 32")


if __name__=="__main__":
    run()
