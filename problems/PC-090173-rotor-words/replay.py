"""Replay exact tests in a temporary directory. Pass worker count as argument."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import subprocess as sp,sys
D=Path(__file__).resolve().parent
def need(v):
    if not v:raise RuntimeError('verification failed')
def run(*args,stdin=None):
    return sp.run(list(map(str,args)),input=stdin,text=True,capture_output=True,check=True).stdout
def report(rows):
    t=[list(map(int,row.split())) for row in rows]
    need(len(t)==127 and all(j==i and n>0 and 0<=d<=34 and 1<=k<=60 for i,(j,n,d,k) in enumerate(t)))
    print('Exclusion strips',len(t),'cells',sum(a[1] for a in t),'max depth',max(a[2] for a in t),'latest step',max(a[3] for a in t),flush=True)
def main(workers):
    print(run(sys.executable,D/'constants.py'),end='')
    with TemporaryDirectory() as tmp:
        p=Path(tmp)
        for name in ('cover','extra','finite','reject'):
            sp.run(['g++','-std=c++17','-O3','-Wall','-Wextra','-fsanitize=undefined','-fno-sanitize-recover=all',str(D/(name+'.cpp')),'-o',str(p/name)],check=True)
        for name in ('cover','extra','finite'):
            seed=(D/'seeds.txt').read_text() if name=='finite' else None
            out=run(p/name,stdin=seed)
            need(out==(D/'trace'/(name+'.log')).read_text())
            print(out,end='')
            if seed:
                log=p/'finite.log';log.write_text(out)
                print(run(sys.executable,D/'words.py',log),end='')
                rows=seed.splitlines()
                for idx in (0,len(rows)-1):
                    fields=rows[idx].split()
                    fields[3]='0'+fields[3][1:]
                    test=sp.run([str(p/'finite')],input=' '.join(fields)+'\n',text=True,capture_output=True)
                    need(test.returncode==1 and 'verification failed' in test.stderr)
                print('PASS two altered labels rejected',flush=True)
        def one(i):return run(p/'reject',i).strip()
        order=[22,23]+[j for j in range(127) if j not in (22,23)]
        with ThreadPoolExecutor(workers) as pool:
            rows=[v for _,v in sorted(zip(order,pool.map(one,order)))]
        report(rows)
        need(rows==(D/'trace'/'strips.txt').read_text().splitlines())
        print('PASS all 127 strips. No unresolved cells.')
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 1)
