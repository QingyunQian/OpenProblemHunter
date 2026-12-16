"""Split complete schedule lines into independently reproducible batches."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
from subprocess import run
import sys
import time


def jobs(w):
    counts=Counter()
    total=0
    work=[]
    for line in Path(f'plan{w}.txt').read_text().splitlines():
        f,g,q,n=map(int,line.split()[:4])
        pair=(f,g)
        i=counts[pair]
        counts[pair]+=1
        if i==0:
            work.append([0,f,g,0,0])
        elif work[-1][0]>350000000:
            work.append([0,f,g,i,i])
        assert work[-1][1:]==[f,g,work[-1][3],i]
        work[-1][4]+=1
        work[-1][0]+=q+n
        total+=q+n
    assert sum(x[0] for x in work)==total
    return sorted(work,reverse=True)


def main():
    w,n,s,N=map(int,sys.argv[1:])
    assert n>=1 and 0<=s<N
    out=Path(f'run{w}')
    out.mkdir(exist_ok=True)
    start=time.monotonic()
    def worker(job):
        i,(total,f,g,lo,hi)=job
        name=out/f'{i:04}'
        dest=name.with_suffix('.out')
        if dest.is_file():
            return
        with name.with_suffix('.err').open('w') as err:
            p=run(['./bucket',*map(str,[w,f,g,lo,hi])],stdout=-1,stderr=err)
        if p.returncode:
            name.with_suffix('.fail').write_bytes(p.stdout)
            raise ValueError((job,p.returncode,p.stdout))
        a,b,k,q,c,m,u,v=map(int,p.stdout.split())
        assert (a,b,k,q+c)==(f,g,hi-lo,total)
        tmp=name.with_suffix('.tmp')
        tmp.write_bytes(p.stdout)
        os.replace(tmp,dest)
        print(i,f,g,lo,hi,total,round(time.monotonic()-start,2),flush=True)
    tasks=list(enumerate(jobs(w)))[s::N]
    print(w,len(tasks),sum(a[0] for i,a in tasks),flush=True)
    with ThreadPoolExecutor(n) as pool:
        list(pool.map(worker,tasks))


if __name__=='__main__':
    main()
