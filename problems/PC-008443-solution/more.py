# SPDX-License-Identifier: Apache-2.0
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from sine import np,run
configs=[(56,56,180,20,3,48,.55,.195),(56,56,180,20,4,48,.55,.195),
         (56,56,180,20,5,48,.55,.195),(56,56,180,20,1,48,-.55,.14),
         (56,56,180,20,2,48,-.55,.14),
         (56,80,180,20,0,72,.55,.195),(56,80,180,20,1,72,.55,.195),(56,80,180,20,2,72,.55,.195)]
if __name__=='__main__':
    if sys.argv[1]=='--pack':
        count=int(sys.argv[2])
        out=[];subs=[]
        for j in range(len(configs)):
            a=0;l=0
            for rank in range(count):
                with np.load('more/%d_%d.npz'%(j,rank)) as f:
                    a+=f['a']
                    l+=int(f['l'])
            out.append(a);subs.append(l)
        np.savez('more.npz',data=out,count=subs,configs=configs)
    else:
        dst=Path('more')
        dst.mkdir(exist_ok=True)
        rank,count=map(int,sys.argv[1:])
        for j,q in enumerate(configs):
            f=dst/('%d_%d.npz'%(j,rank))
            if f.exists():continue
            a,l=run(*q[:5],rank,count,*q[5:])
            np.savez(f,a=a,l=l)
            print('saved',j,rank,l,flush=True)
        print('DONE',rank)
