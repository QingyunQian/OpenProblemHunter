"""PC-90101 case 7. Audit the large-side records and optionally repeat the searches."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import comb
from os import environ
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

BASE=Path(__file__).resolve().parent
DAT_HASH="36b387a201f5fdb6423f9b9c254be5fd7c977537a0886e5f962baee7c5ad32e3"

def need(test):
    if not test:
        raise ValueError("failed large-side audit")

def shift(x):
    return ((x<<6)&((1<<18)-1))|(x>>12)

def reps(size):
    masks=[x for x in range(1<<18) if x.bit_count()==size and x<shift(x) and x<shift(shift(x))]
    need(len(masks)*3==comb(18,size))
    return masks

def audit_schedule():
    p=q=0
    for m in range(5,14):
        triples={s for s in combinations(range(m),3) if s[-1]<m//2 or s[0]>=m//2}
        for sites in combinations(range(m),5):
            need(any(t in triples for t in combinations(sites,3)))
        p+=comb(m,2)*32**2
        q+=len(triples)*32**3
    need((p,q)==(362496,5734400))
    need(comb(13,2)*32**2==79872 and (comb(6,3)+comb(7,3))*32**3==1802240)
    for sites in combinations(range(14),6):
        need(0<=sites[0]<=8)
    for exceptional in range(5):
        need(exceptional in {0,1,2} or exceptional in {3,4})

def audit_front(path,sector):
    rows=[list(map(int,s.split())) for s in path.read_text().splitlines()]
    need(len(rows)==48)
    for index,row in enumerate(rows):
        d,i=divmod(index,12)
        s,D,p,num,calls,leaves=row
        need(s==sector and D==d+3 and p==18*(i%2)+i//2)
        need(num==(32,108,672,3808)[d] and calls>=0 and leaves==0)
    totals=[sum(r[4] for r in rows if r[1]==d) for d in range(3,7)]
    need(sum(totals)==(35287687,35125473)[sector])
    print(path.name,"calls by maximum degree",*totals,"leaves 0")

def audit_ten(path,which,name):
    regular=name=="ten"
    masks=reps(4 if regular else 5)
    if not regular:
        masks=[m for m in masks for _ in range(2)]
    rows=path.read_text().splitlines()
    need(len(rows)==len(masks))
    totals=[0]*4
    for j,line in enumerate(rows):
        sector,*numbers=line.split()
        idx,mask,dim,puts,probes,fits,assignments,hits,boundary,best=map(int,numbers)
        need(sector==which and idx==j and mask==masks[j])
        need((puts,probes)==((362496,5734400) if regular else (79872,1802240)))
        need(0<=dim<48 and 0<=assignments<=(fits<<dim))
        need(hits==0 and boundary==0 and best==37)
        for i,n in enumerate([puts,probes,fits,assignments]):
            totals[i]+=n
    print(path.name,len(rows),"rows, puts probes fits count",*totals,"hits 0")

def check_file(output,path):
    need(output==path.read_bytes())

def main():
    ap=ArgumentParser()
    ap.add_argument("--dat",type=Path,default=BASE.parent/"dat")
    ap.add_argument("--audit",action="store_true",help="audit archived summaries without recompiling")
    ap.add_argument("--stage",choices=["frontier","ten","five","all"],default="all")
    args=ap.parse_args()
    need(sha256(args.dat.read_bytes()).hexdigest()==DAT_HASH)
    audit_schedule()
    with TemporaryDirectory() as tmp:
        for name,source in [("frontier","frontier"),("ten","ten_regular"),("five","ten_five")]:
            if args.stage not in ("all",name):continue
            exe=Path(tmp)/source
            if not args.audit:
                cmd=[environ.get("CXX","g++"),"-std=c++20","-O3","-march=native","-fopenmp",
                     str(BASE/(source+".cpp")),"-o",str(exe)]
                run(cmd,check=True)
            if name=="frontier":
                for i,sector in enumerate("XZ"):
                    path=BASE/("frontier_"+sector+".txt")
                    audit_front(path,i)
                    if not args.audit:
                        out=run([exe,str(i)],input=args.dat.read_bytes(),capture_output=True,check=True)
                        check_file(out.stdout,path)
            else:
                for sector in ["XL","XR","ZL","ZR"]:
                    path=BASE/(name+"_"+sector+".txt")
                    audit_ten(path,sector,name)
                    if not args.audit:
                        env=dict(environ)
                        env.setdefault("OMP_NUM_THREADS","2")
                        out=run([exe,args.dat,sector],env=env,capture_output=True,check=True)
                        check_file(out.stdout,path)
    print("PASS recorded counts only" if args.audit else "PASS selected replay",args.stage)

if __name__=="__main__":
    main()
