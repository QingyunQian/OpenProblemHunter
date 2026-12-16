"""Offline verifier for PC-90101. The two full searches prove the lower bound."""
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
tools = runpy.run_path(str(ROOT/"audit.py"))
FILES = {
    "X":"fa69b1f690309c660a7aaecbc095a7f13b536e6754835e5c8ff5a07b4c44db8c",
    "Z":"7ca684d83708d9794a78c09cf0bd041136adeb64cafa09de1a48e5e2a5828551",
}
CPP = [os.environ.get("CXX","g++"), "-std=c++20", "-O3", "-march=native",
       "-fopenmp", "-Wall", "-Wextra", "-D_GLIBCXX_ASSERTIONS"]


def positive(tmp, graph):
    src = (ROOT/"tag.cpp").read_text()
    assert src.count("constexpr int cutoff=36;")==src.count("abort();")==1
    src = src.replace("constexpr int cutoff=36;","constexpr int cutoff=38;")
    src = src.replace("abort();","std::exit(19);")
    ctl = tmp/"positive.cpp"
    ctl.write_text("#include <cstdlib>\n"+src)
    exe = tmp/"positive"
    subprocess.run(CPP+[ctl,"-o",exe],check=True)
    raw = tools["direct"]()
    for sector,idx in [("X",1069),("Z",2659)]:
        p = subprocess.run([exe,graph,sector,str(idx),str(idx+1)],text=True,
                           capture_output=True,env={**os.environ,"OMP_NUM_THREADS":"1"})
        assert p.returncode==19, p.stderr
        items = p.stderr.split()
        assert items[:3]==["WITNESS",str(idx),"38"]
        supp = list(map(int,items[3:]))
        assert len(supp)==38 and sorted(set(supp))==supp
        assert 0<=supp[0]<=supp[-1]<864
        check,stab = raw[::-1] if sector=="X" else raw
        v = tools["mask"](supp)
        assert all((x&v).bit_count()%2==0 for x in check)
        assert len(tools["basis"](stab+[v]))==429
        print(sector,"positive",idx,"weight 38, rank 429",*supp,flush=True)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--mode",choices=("audit","positive","full","alternate"),default="full")
    ap.add_argument("--sector",choices=("X","Z"),help="limit only the exhaustive part")
    args=ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS","4")
    os.environ["OMP_DYNAMIC"]="false"
    with TemporaryDirectory() as work:
        tmp=Path(work)
        graph=tmp/"graph.txt"
        for s,want in FILES.items():
            assert sha256((ROOT/f"{s}36.txt").read_bytes()).hexdigest()==want
        tools["main"](graph)
        if args.mode=="audit":
            print("Record audit passed. No exhaustive search in this mode.")
            return
        if args.mode=="positive":
            positive(tmp,graph)
            return
        src=ROOT/"tag.cpp"
        alt=args.mode=="alternate"
        if alt:
            src=tmp/"alt.cpp"
            subprocess.run([os.sys.executable,"-IS",ROOT/"alternate.py","build",src],check=True)
        exe=tmp/"verify"
        subprocess.run(CPP+[src,"-o",exe],check=True)
        for sec in args.sector or "XZ":
            fresh=tmp/f"{sec}.txt"
            with fresh.open("wb") as out:
                subprocess.run([exe,graph,sec],check=True,stdout=out)
            saved=ROOT/f"{sec}36.txt"
            if alt:
                subprocess.run([os.sys.executable,"-IS",ROOT/"alternate.py","compare",saved,fresh],check=True)
            else:
                assert fresh.read_bytes()==saved.read_bytes()
            print(sec,args.mode,"PASS, no logical through 36, odd weights excluded, distance 38",flush=True)
        if not args.sector:
            print("PC-90101 PASS d_X = d_Z = d = 38")


if __name__=="__main__":
    main()
