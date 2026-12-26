# SPDX-License-Identifier: Apache-2.0
import subprocess,io,tempfile
from pathlib import Path
import numpy as np
with tempfile.TemporaryDirectory() as folder:
    exe=str(Path(folder)/'glass')
    subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','glass.cpp','-o',exe],check=True)
    for reps,sub in [(960,10),(180,20)]:
        s=subprocess.check_output([exe,*map(str,[reps,sub,603092,.021])]).decode()
        m=np.loadtxt(io.StringIO(s))
        assert len(m)==20*reps
        print(reps,sub,'mean starting energy %.6f'%m[:,8].mean())
        rng=np.random.default_rng(152)
        weight=rng.multinomial(reps,np.ones(reps)/reps,size=4000)
        def numbers(z):return ' '.join(f'{v:.4f}' for v in z)
        def ci(z):return numbers(np.quantile(z,[.025,.975]))
        for cut in (.025,.04):
            for band in (1,3):
                for tau in (0,64,16,4,1):
                    k=m[(m[:,1]==band)&(m[:,2]==tau)&(m[:,3]==cut)]
                    assert all(k[:,0]==np.arange(reps))
                    P=k[:,4:8]
                    t=P.sum(axis=0)
                    scores=t[1:]/t[0]
                    if tau==0:
                        v=k[k[:,10]>=0,10]
                        print('span sample, quartiles, crossings',len(v),np.quantile(v,[.25,.5,.75]),int(sum(k[:,11])))
                    print(cut,band,tau,int(t[0]),sum(P[:,0]>0),numbers(scores),end=' ' if sub==10 else '')
                    if sub==10:
                        a=weight @ P
                        assert min(a[:,0])>0
                        r,h,g=(a[:,1:]/a[:,0,None]).T
                        if tau==0:R=r
                        print('CI',ci(r),ci(r-h),ci(r-R),ci(g-r))
                    else:print()
