"""Priority run for weight 23. The record format matches dispatch.py."""
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import signal
from subprocess import run
import sys
import time

from dispatch import jobs

if not __debug__:
    raise RuntimeError("Assertions required")
side=int(sys.argv[1])
assert side in [0,1]
w=23
out=Path("run23")
out.mkdir(exist_ok=True)
start=time.monotonic()
tasks=list(enumerate(jobs(w)))[side::2]
print(w,len(tasks),sum(a[0] for i,a in tasks),flush=True)

def safe():
    if any(out.glob('*.fail')) or any(Path('../direct/run22').glob('*.fail')) or Path('pause23').exists():
        raise RuntimeError('Inspect incomplete output or witness')

def work(job):
    i,(total,f,g,lo,hi)=job
    path=out/f'{i:04}'
    if path.with_suffix('.out').is_file():return
    safe()
    with path.with_suffix('.err').open('w') as err:
        p=run(['./bucket',*map(str,[w,f,g,lo,hi])],stdout=-1,stderr=err)
    if p.returncode:
        path.with_suffix('.fail').write_bytes(p.stdout)
        raise ValueError((job,p.returncode,p.stdout))
    a,b,k,q,c,m,u,v=map(int,p.stdout.split())
    assert (a,b,k,q+c)==(f,g,hi-lo,total)
    tmp=path.with_suffix('.tmp')
    tmp.write_bytes(p.stdout)
    os.replace(tmp,path.with_suffix('.out'))
    print(i,f,g,lo,hi,total,round(time.monotonic()-start,2),flush=True)

todo=[job for job in tasks if not (out/f"{job[0]:04}.out").is_file()]
active=[]
with ThreadPoolExecutor(20) as pool:
    while todo or active:
        safe()
        for f in active.copy():
            if f.done():f.result();active.remove(f)
        other=len(list(Path('../direct/run22').glob('*.out')))
        limit=4 if other<422 else 20
        memory=int(Path('/proc/meminfo').read_text().split('MemAvailable:')[1].split()[0])
        while len(active)<limit and todo and memory>50000000:
            active.append(pool.submit(work,todo.pop(0)))
            memory-=6500000
        time.sleep(1)
print("Finished",side,flush=True)
