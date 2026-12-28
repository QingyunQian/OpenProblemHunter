"""PC-90091. Generate or independently read the cap-40 trees on CPU."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import ModuleType
import argparse
import hashlib
import os
import subprocess
import tempfile
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import patch40

SOURCE = {
    'replay38.py': '7c06ad1583a4b9b044bcf815d170b8b398968f9f404d9e93c66c5a7014f2200c',
    'patch38.py': '20b3f850eb1ddc4349f246470a7c82d96a623795a50cfe4980b6f6efc88b6372',
    'active.patch': 'bb5c10996851850e3ebc6f04277ddee69c1b9eb6b94669c8f8db784baee8045e',
}
FINAL = {
    "p40.cc": "a72b8630e186a80f703fa5faccaf612a2c0dc05878f9d2abaa20f8a3effadac9",
    "r40.cc": "f734942c5bd81c1cdcf01f77c798c2c7d1319aadf4df236d7b8e26cfa651a174",
}
PARTS = 1536


def require(test, reason):
    if not test:
        raise ValueError(reason)


def prepare(deps, tmp):
    for name, digest in SOURCE.items():
        data = (deps / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, "wrong file " + name)
    path = deps / "replay38.py"
    prev = ModuleType("replay38")
    prev.__file__ = str(path)
    exec(compile(path.read_bytes(), str(path), "exec"), prev.__dict__)
    base, original = prev.prepare(deps, tmp)
    subprocess.run(["patch", "--fuzz=0", "-s", "-o", "p40.cc", "p38.cc",
                    str(HERE / "priorities.patch")], check=True, cwd=tmp)
    (tmp / "r40.cc").write_text(patch40.patch((tmp / "r38.cc").read_text()))
    for name, program in [("p40.cc","produce"), ("r40.cc","reader")]:
        require(base.digest(tmp / name)==FINAL[name], "generated source " + name)
        subprocess.run([os.environ.get("CXX","c++"), "-O3", "-march=native", "-std=c++17",
                        str(tmp / name), "-o", str(tmp / program)], check=True)
    return base, original


def controls(base, old, tmp):
    tree, pre = tmp / "small.bin", tmp / "small.pre"
    cases = [(9,15,14,2513,0), (9,15,16,12871,1),
             (18,30,26,1054931,0), (18,30,22,68123,0)]
    for n,m,w,nodes,found in cases:
        pay, hx, hz = old.audit(n,m,False)
        base.run(tmp / "produce", tree, 0, 1, pay(w,False))
        log = base.run(tmp / "reader", tree, 0, 1, pay(w,True), pre, rc=found)
        hits = [line for line in log.splitlines() if line.startswith("LOGICAL ")]
        require(len(hits)==found and f"checked {nodes} " in log, "control")
        for hit in hits:
            old.verify_logical(hx, hz, list(map(int, hit.split()[1:])), 16)
        print("control",n,m,w,"nodes",nodes,"logicals",found)
    records = []
    for i in range(5):
        base.run(tmp / "produce", tree, i, 5, pay(22,False))
        log = base.run(tmp / "reader", tree, i, 5, pay(22,True), pre)
        records.append((log, pre.read_bytes()))
    require(base.combine(tmp,pay(22,True),records)["checked"]==68123, "partition")
    clean = tree.read_bytes()
    for corrupted in [clean[:-1], clean+b"\0", bytes([clean[0]^1])+clean[1:]]:
        tree.write_bytes(corrupted)
        p = subprocess.run([str(tmp / "reader"),str(tree),"4","5",str(pre)],
                           input=pay(22,True),capture_output=True)
        require(p.returncode==2 and b"INVALID" in p.stderr, "damaged proof accepted")
    print("rejected truncated, extended and flipped-root files")


def summarize(base,tmp,folder,payload,records):
    require(len(records)==PARTS, "missing parts")
    base.display(folder,records)
    total=base.combine(tmp,payload,records)
    require(total["frontier"]==41280 and total["logicals"]==0, "proof failed")
    print("PASS 42 <= dX = dZ <= 48")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("deps",type=Path)
    ap.add_argument("--mode",choices=["controls","generate","verify"],default="controls")
    ap.add_argument("--trees",type=Path,default=Path("trees40"))
    ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--first",type=int,default=0,help="first part to process, inclusive")
    ap.add_argument("--stop",type=int,default=PARTS,help="past last part, exclusive")
    args=ap.parse_args()
    require(1<=args.jobs<=PARTS and 0<=args.first<args.stop<=PARTS,"range")
    with tempfile.TemporaryDirectory() as raw:
        tmp=Path(raw).resolve()
        base,old=prepare(args.deps.resolve(),tmp)
        controls(base,old,tmp)
        if args.mode=="controls":
            return
        pay,_,_=old.audit(18,30,True)
        gen,read=pay(40,False),pay(40,True)
        folder=args.trees.resolve()
        if args.mode=="generate":
            folder.mkdir(parents=True,exist_ok=True)

        def one(i):
            tree=folder / f"{i}.bin"
            pre=tmp / f"{i}.pre"
            if args.mode=="generate":
                require(not tree.exists(), "existing file "+str(tree))
                base.run(tmp / "produce",tree,i,PARTS,gen)
            log=base.run(tmp / "reader",tree,i,PARTS,read,pre)
            return log,pre.read_bytes()

        with ThreadPoolExecutor(args.jobs) as pool:
            records=list(pool.map(one,range(args.first,args.stop)))
        if args.first==0 and args.stop==PARTS:
            summarize(base,tmp,folder,read,records)
        else:
            for i,(log,_) in enumerate(records,args.first):
                print("part",i,base.digest(folder / f"{i}.bin"),base.counters(log))
            print("partial replay only")

if __name__=="__main__":
    main()
