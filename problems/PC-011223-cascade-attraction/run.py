from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,sys,time
def one(x):
    n,e,d,h,i=x
    key=f'N{n}-e{e}-D{d}-h{h}-{i}'
    seed=1050000+100000*i+1000*n+100*e+10*d+h
    args=['./cascade',str(n),str(e/100),str(d/10),str(h/1000),'8','64',str(seed),str(2**((n-8)//2))]
    start=time.monotonic()
    r=subprocess.run(args,stdout=subprocess.PIPE,check=True)
    Path('data/'+key+'.txt').write_bytes(r.stdout)
    print(key,*args,round(time.monotonic()-start,2),flush=True)
Path('data').mkdir(exist_ok=True)
# Stable unique stream index determined by parameter-list position.
jobs=[(n,e,d,h,20*j+i) for j,(n,e,d,h) in enumerate([
    (20,15,10,7),(20,15,10,14),(20,15,7,14),(20,15,15,14),
    (20,5,10,14),(17,15,10,14),(14,15,10,14),(20,15,10,28)])
    for i in range(12)]
with ThreadPoolExecutor(int(sys.argv[1])) as pool:
    list(pool.map(one,jobs))
