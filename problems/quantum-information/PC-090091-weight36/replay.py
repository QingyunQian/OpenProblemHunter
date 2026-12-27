"""Reproduce PC-90091 at cap 36 on a remote CPU. Requires the pinned #3486 source."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import os
import subprocess
import tempfile
from types import ModuleType
from patch_reader import patch

HERE = Path(__file__).resolve().parent
SOURCE = "19347c770bf18b8355f70cd35ed8142057e99c04cd1e13ecfb03a53031877f57"
PRODUCER = "9e8df9f643e06b23da91dd9485446d08a03a8a5222c1193857ae3f2b14fe8a5c"
READER = "fad40d131a9dbfad587d817ae7f766c136c22d14df3d857452147748d4e9528a"
FIELDS = "checked splits symmetry empty packing zero_syndrome logicals frontier dual weighted".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with open(path,"rb") as src:
        for chunk in iter(lambda: src.read(1<<20),b""):
            h.update(chunk)
    return h.hexdigest()


def sources(src, tmp):
    # Use the prior submission as an external dependency. Do not execute a
    # changed download. Its optional data files are unnecessary.
    body = src.read_bytes()
    require(hashlib.sha256(body).hexdigest()==SOURCE,"wrong upstream revision")
    old = ModuleType("prior_submission")
    old.__file__ = str(tmp/"verify_all.py")
    exec(compile(body,str(src),"exec"),old.__dict__)
    (tmp/"generator.cc").write_text(old.GENERATOR)
    subprocess.run(["patch","-s","-o","produce.cc","generator.cc",
                    str(HERE/"generator.patch")],check=True,cwd=tmp)
    (tmp/"reader.cc").write_text(patch(old.CHECKER))
    for name, expected in (("produce",PRODUCER),("reader",READER)):
        path = tmp/(name+".cc")
        require(digest(path)==expected,"unexpected source after patching "+name)
        subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17",
                        "-march=native",str(path),"-o",str(tmp/name)],check=True)
    return old


def run(exe, tree, part, parts, data, prefix=None, rc=0):
    cmd = [str(exe),str(tree),str(part),str(parts)]
    if prefix is not None:
        cmd.append(str(prefix))
    p = subprocess.run(cmd, input=data, stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    require(p.returncode==rc,f"{cmd} failed {p.returncode} {p.stdout[-500:]} {p.stderr[-500:]}")
    return p.stdout.decode()


def counters(t):
    tokens=t.split()
    require(tokens[::2]==FIELDS and len(tokens)==2*len(FIELDS),"unexpected reader record")
    v=dict(zip(FIELDS,map(int,tokens[1::2])))
    require(all(x>=0 for x in v.values()) and v["logicals"]==0,"logical or negative count")
    require(v["checked"]==sum(v[k] for k in FIELDS if k not in
                             ("checked","frontier","logicals")),"reader accounting")
    return v


def packed(prefix):
    require(set(prefix)<={0,1},"prefix alphabet")
    a=bytearray((len(prefix)+7)//8)
    for j,b in enumerate(prefix):
        a[j//8] |= b << (j%8)
    return bytes(a)


def combine(tmp,data,records):
    # All shards replay the same top tree through depth seven. Run the
    # checker on that top alone to count each of its leaf categories once.
    stats=[counters(t) for t,_ in records]
    prefix=records[0][1]
    require(all(b==prefix for _,b in records),"prefix mismatch")
    count=stats[0]["frontier"]
    require(count>0 and all(x["frontier"]==count for x in stats),"unequal frontier")
    top=tmp/"top.bin"
    top.write_bytes(packed(prefix))
    # With IDs 0,...,count-1, the empty shard numbered count owns no ID.
    check=tmp/"top.checked"
    baseline=counters(run(tmp/"reader",top,count,count+1,data,check))
    require(check.read_bytes()==prefix and baseline["checked"]==len(prefix)
            and baseline["frontier"]==count,"prefix replay")
    total={key:sum(row[key] for row in stats)-(len(records)-1)*baseline[key] for key in FIELDS}
    require(all(x>=0 for x in total.values()),"invalid totals")
    print("common prefix",len(prefix),"frontier",count,
          "prefix SHA256",hashlib.sha256(prefix).hexdigest())
    print("prefix counts",baseline)
    print("distinct tree nodes",total)
    return total


def controls(old,tmp):
    for n,m,w,nodes,hits in [(9,15,14,3634,0),(9,15,16,21103,1),(18,30,22,117772,0)]:
        pay,hx,hz=old.audit(n,m,False)
        tree,pre=tmp/"small.bin",tmp/"small.pre"
        run(tmp/"produce",tree,0,1,pay(w,False))
        out=run(tmp/"reader",tree,0,1,pay(w,True),pre,rc=hits)
        logs=[line for line in out.splitlines() if line.startswith("LOGICAL ")]
        require(len(logs)==hits and f"checked {nodes} " in out,"control count")
        for line in logs:
            supp=list(map(int,line.split()[1:]))
            require(len(supp)==16,"wrong control weight")
            old.verify_logical(hx,hz,supp,16)
        print("control",n,m,w,"nodes",nodes,"logicals",hits)
    records=[]
    for part in range(3):
        run(tmp/"produce",tree,part,3,pay(22,False))
        out=run(tmp/"reader",tree,part,3,pay(22,True),pre)
        records.append((out,pre.read_bytes()))
    require(combine(tmp,pay(22,True),records)["checked"]==117772,"partition control")
    clean=tree.read_bytes()
    for corrupted in (clean[:-1],clean+b"\0",bytes([clean[0]^1])+clean[1:]):
        tree.write_bytes(corrupted)
        proc = subprocess.run([str(tmp/"reader"),str(tree),"2","3",str(pre)],
                              input=pay(22,True),capture_output=True)
        require(proc.returncode not in (0,1) and b"INVALID" in proc.stderr+proc.stdout,
                "altered certificate accepted")
    print("truncation, extension and changed root rejected")


def do_parts(old,tmp,folder,jobs,mode):
    pay,_,_=old.audit(18,30,True)
    parts=24
    def part(i):
        tree=folder/f"{i}.bin"
        pre=tmp/f"{i}.pre"
        if mode=="generate":
            # Never overwrite a supplied shard.
            require(not tree.exists(),f"existing certificate {tree}")
            run(tmp/"produce",tree,i,parts,pay(36,False))
        out=run(tmp/"reader",tree,i,parts,pay(36,True),pre)
        return out,pre.read_bytes()
    with ThreadPoolExecutor(jobs) as pool:
        records=list(pool.map(part,range(parts)))
    display(folder,records)
    total=combine(tmp,pay(36,True),records)
    require(total["logicals"]==0,"weight at most 36 found")
    print("PASS 38 <= dX = dZ <= 48")


def display(folder,records):
    print("part bytes sha256",*FIELDS)
    for i,(s,b) in enumerate(records):
        t=folder/f"{i}.bin"
        v=counters(s)
        require(t.stat().st_size==(v["checked"]+7)//8,"length")
        print(i,t.stat().st_size,digest(t),*(v[k] for k in FIELDS))


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("upstream",type=Path,help="pinned verify_all.py from #3486")
    a.add_argument("--mode",choices=["controls","generate","verify"],default="controls")
    a.add_argument("--jobs",type=int,default=1)
    a.add_argument("--trees",type=Path,default=Path("trees36"))
    args=a.parse_args()
    require(1<=args.jobs<=24,"jobs")
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d).resolve()
        old=sources(args.upstream,tmp)
        controls(old,tmp)
        if args.mode!="controls":
            if args.mode=="generate":
                args.trees.mkdir(parents=True,exist_ok=True)
            do_parts(old,tmp,args.trees.resolve(),args.jobs,args.mode)


if __name__=="__main__":
    main()
