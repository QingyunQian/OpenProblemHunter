import os,subprocess,tempfile
import numpy as np
from scipy.optimize import root
def theory(T,p=3):
 def eq(x):
    q,m=x
    r=1-q
    s=r+m*q
    return [p*q**(p-2)*r*s/(2*T*T)-1,m*m*q**p/(2*T*T)+np.log(r/s)+m*q/s]
 q,m=root(eq,[.8,.7]).x
 A=1/(1-q);B=-q*A/(1-q+m*q)
 a=A*A+2*A*B+2*B*B-p*(p-1)*q**(p-2)/(2*T*T)
 b=A*B+2*B*B
 c=2*B*B
 M=np.array([[a,2*(m-2)*b,(m-2)*(m-3)*c/2],
 [b,a+(m-2)*b+(m-3)*c,(m-3)*b+(m-3)*(m-4)*c/2],
 [c,4*b+2*(m-4)*c,a+2*(m-4)*b+(m-4)*(m-5)*c/2]])
 V=np.linalg.solve(M,[1,0,0])
 print(T,q,m,eq([q,m]),a-2*b+c,V,V[0]-V[-1])

 if max(abs(np.array(eq([q,m]))))>1e-9:raise ValueError('saddle')
 print('same thermal, state, disorder',V[0]-V[2],m*V[2]/2,(1-m/2)*V[2])
 rng=np.random.default_rng(1238)
 r=np.ones(20000);S=np.zeros_like(r);C=np.zeros_like(r)
 for j in range(1,801):
    t=r*rng.beta(1-m,j*m,len(r));r-=t
    C+=4*S*t*t
    S+=t*t
    if j in (100,800):
        prob=C/(1-S)**2
        print('PD truncation',j,'distinct pair collision, SE, cross thermal, state, disorder',prob.mean(),prob.std()/np.sqrt(len(r)),1-q*q,q*q*(1-prob.mean()),q*q*prob.mean())
theory(.4)
def stats(n,dat):
    rng=np.random.default_rng(582)
    d=dat.reshape(18,2,400,n+1)
    print('n,energy,mean absolute replica-run gap',n,d[:,:,:,0].mean(),np.abs(np.diff(d[:,:,:,0].mean(axis=-1),axis=1)).mean())
    for th in (.35,.45,.55):
        values=[[],[]]
        blocks=[[],[]]
        for a,b in d[:,:,:,1:]:
            q=a@b.T/n
            if np.max(abs(q))>1+1e-8:raise ValueError('norm')
            i,j,k,l=rng.integers(0,400,size=(4,70000))
            uncor=(abs(i-j)>35)&(abs(k-l)>35)
            for t in [0,1]:
                sub=q[(q>th)==t]
                if len(sub)==0:raise ValueError('empty sector')
                values[t].append([sub.mean(),n*sub.var(),len(sub)/q.size])
                m=(q[i,k]>th)&(q[j,l]>th)&uncor
                m&=((q[i,l]>th)==t)&((q[j,k]>th)==t)
                m&=(((a[i]*a[j]).sum(axis=1)/n>th)==t)&(((b[k]*b[l]).sum(axis=1)/n>th)==t)
                aa=(a[i[m]]*a[j[m]]).sum(axis=1)/n
                bb=(b[k[m]]*b[l[m]]).sum(axis=1)/n
                blocks[t].append([len(aa),.5*n*np.sum((aa-bb)**2)])
        for name,A,H in zip(['low','high'],values,blocks):
            def calc(A,H):
                mean,var,prob=A.T
                return np.array([prob.mean(),mean.mean(),var.mean(),n*mean.var(ddof=1),H[:,1].sum()/H[:,0].sum()])
            A,H=np.array(A),np.array(H)
            est=calc(A,H)
            loo=np.array([calc(np.delete(A,i,axis=0),np.delete(H,i,axis=0)) for i in range(len(A))])
            print(th,name,'mass mean within across thermal4',np.round(est,4),'jack',np.round(loo.std(axis=0)*np.sqrt(17),4))
def analyse(path):
    with open(path) as f:
        for n in (14,24):
            data=np.loadtxt(f,max_rows=18*800)
            stats(n,data[:,3:])
if os.environ.get('SAMPLE_FILE'):
    analyse(os.environ['SAMPLE_FILE'])
else:
    with tempfile.TemporaryDirectory() as td:
        subprocess.run(['g++','-O3','-std=c++17','sphere.cpp','-o',td+'/s'],check=True)
        with open(td+'/out','w') as o:subprocess.run([td+'/s'],stdout=o,check=True)
        analyse(td+'/out')
