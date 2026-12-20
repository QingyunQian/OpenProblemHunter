"""Out-of-sample checks after identifying the alternating sink effect."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,sys
def launch(z):
    n,e,d,i=z
    key=f'N{n}-e{e}-D{d}-h14-{i}'
    args=['./cascade',str(n),str(e/100),str(d/10),'.014','8','64',str(50000000+100000*i+1000*n+10*d),str(2**((n-8)//2))]
    Path('sinks/'+key+'.txt').write_bytes(subprocess.check_output(args))
    print(key,*args,flush=True)
Path('sinks').mkdir(exist_ok=True)
jobs=[(n,e,d,i) for n,e in [(17,15),(20,5)] for d in [7,15] for i in range(12)]
with ThreadPoolExecutor(int(sys.argv[1])) as pool:list(pool.map(launch,jobs))
