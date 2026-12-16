"""Positive controls. Change one tag bit in temporary, artificial copies."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import small

CASES=[(5,0,57,203,346),(6,0,24,91,774),(7,0,27,91,452),(8,3,27,56,450)]

def run(tmp,exe):
    path=small.ROOT.parent/"dat"
    assert small.digest(path)==small.INPUT["R"]
    raw=path.read_text().splitlines()
    hx=[tuple(map(int,l.split())) for l in raw[866:]]
    prim,_=small.plans(tmp/"cover.txt")
    for s,i,j,ix,q in CASES:
        hz=[list(map(int,l.split())) for l in raw[2:866]]
        f=list(prim)[ix]
        # A sum of two X-stabilizer rows in the first block of H_X.
        def row(k):
            return {p for p,(u,_,a,_,_) in enumerate(hx) if k//12==u and (a>>(k%12))&1}
        support=row(i)^row(j)
        assert len(support)<=36 and q in support
        assert len({hz[p][1] for p in support})==s and not (f>>hz[q][1]&1)
        def syndrome(word):
            acc=0
            for p in word:
                u,v,a,b,t=hz[p]
                acc^=(a<<(12*u)) | (b<<(216+12*v)) | (t<<432)
            return acc
        assert syndrome(support)==0
        hz[q][4]^=1
        assert syndrome(support)==1<<432
        artificial=tmp/"control.dat"
        raw2=raw[:2]+[" ".join(map(str,x)) for x in hz]+raw[866:]
        artificial.write_text("\n".join(raw2)+"\n")
        lines=subprocess.check_output([str(exe),str(artificial),"X",str(ix),str(ix+1)],cwd=tmp)
        r=lines.decode("ascii").split()
        assert r[0]=="X" and (int(r[1]),int(r[2]))==(ix,f)
        hits=int(r[4+(s-4)*6+4])
        w=int(r[34])
        returned=set(map(int,r[35:]))
        assert hits>0 and len(returned)==len(r[35:])==w<=len(support)
        assert q in returned and all(0<=p<864 for p in returned) and syndrome(returned)==1<<432
        print("artificial",s,"source case, mask",ix,"hits in designated search",hits,"best returned weight",w)

if __name__=="__main__":
    with TemporaryDirectory() as wd:
        tmp=Path(wd)
        cxx=os.environ.get("CXX","g++")
        flags=[cxx,"-std=c++20","-O3","-march=native"]
        for name in ("cover","small"):
            subprocess.run(flags+["-fopenmp",str(small.ROOT/(name+".cpp")),"-o",name],cwd=tmp,check=True)
        (tmp/"cover.txt").write_bytes(subprocess.check_output([str(tmp/"cover")],cwd=tmp))
        os.environ["OMP_NUM_THREADS"]="1"
        run(tmp,tmp/"small")
