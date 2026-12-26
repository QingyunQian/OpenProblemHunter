# SPDX-License-Identifier: Apache-2.0
import numpy as np, subprocess
from math import factorial
from pathlib import Path
rng=np.random.default_rng(78919)
labels=[]
for m in [1,1,2,2,4,4,6,6]:
    a=np.exp(2j*np.pi*rng.random(m+1))/np.sqrt([(m+1)*factorial(j) for j in range(m+1)])
    labels.append(' '.join(map(str,[m,20000,120,.02,*a.view(float)])))
s='\n'.join(labels)+'\n'
Path('inputs.txt').write_text(s)
subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','walk.cpp','-o','walk'],check=True)
with open('walk.txt','w') as out:subprocess.run(['./walk'],input=s,text=True,stdout=out,check=True)
