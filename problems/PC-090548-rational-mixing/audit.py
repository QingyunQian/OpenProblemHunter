"""python3 audit.py 9. All acceptances use integers only."""
from graphs import graphs
from exact import mix,double_star
from search import seek,valid
from collections import Counter
import numpy as np
import sys
def run(nmax):
    count=Counter()
    for i,g in enumerate(graphs(nmax)):
        n=len(g)
        M,w=mix(g)
        if M is None:mode='repeated'
        elif not M:mode='equal'
        elif double_star(M,w):mode='star'
        else:
            seed=sum(x<<(n*i) for i,x in enumerate(g))
            T=seek(M,w,np.random.default_rng(seed),30)
            if T is None:
                print('UNRESOLVED',g,flush=True)
                mode='failed'
            else:
                if not valid(M,w,T):raise ArithmeticError(g)
                mode='rational'
        count[n,mode]+=1
        if (i+1)%25000==0:print('graphs',i+1,'failed',sum(t for (n1,k),t in count.items() if k=='failed'),flush=True)
    for n in range(3,nmax+1):
        print(n,*[count[n,m]for m in ('repeated','equal','star','rational','failed')])
    if any(k=='failed'and t for (_,k),t in count.items()):raise ArithmeticError('unresolved instances')
    print('All connected classes processed:',sum(count.values()))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use Python with assertions enabled")
    run(int(sys.argv[1]))
