"""Strain loading, random sequential avalanche resolution."""
import subprocess,tempfile,io
import numpy as np
def kernel(l,a):
    q=2*np.pi*np.fft.fftfreq(l)
    if a:q=2*np.sin(q/2)
    den=np.add.outer(q*q,q*q)
    den[0,0]=1
    K=-4*np.outer(q*q,q*q)/den**2
    K[0,0]=-1
    assert K.max()<=0 and K.min()>=-1-1e-12
    return ' '.join(map(str,np.fft.ifft2(K).real.ravel().tolist()))
L=np.array([8,12,16,24,32,48])
B=6
def cut(z):
    a=z.sum(0)
    return np.stack([a[:,2]/a[:,1],a[:,4]/a[:,3]])
def slopes(z):
    c=cut(z)
    return np.array([np.polyfit(np.log(L[j:]),np.log(x[j:]),1)[0] for x in c for j in (0,2,3)])
def jk(g,z):
    a=g(z)
    b=np.array([g(np.delete(z,j,axis=0)) for j in range(B)])
    return a,np.sqrt(B-1)*b.std(axis=0)
def fmt(x):return ' '.join('%.5f'%p for p in x)
with tempfile.TemporaryDirectory() as t:
    f=t+'/ava'
    subprocess.run(['g++','-O3','-std=c++17','ava.cpp','-o',f],check=True)
    results=[]
    for a in (0,1):
        for frac in (1.,.6):
            inputs=''.join(f"{l} {25299+1000*b+50*a+100*int(frac*10)+l} {frac}\n{kernel(l,a)}\n" for b in range(B) for l in L)
            z=np.loadtxt(io.BytesIO(subprocess.check_output([f],input=inputs.encode()))).reshape(B,len(L),7)
            print('lattice,reset fraction',a,frac)
            v,se=jk(cut,z)
            for l,x,y,r in zip(L,v.T,se.T,z.transpose(1,0,2)):
                print(l,int(r[:,0].sum()),'cut and SE',fmt(x),fmt(y),'nonpositive',int(r[:,5].sum()),'post stress',fmt([r[:,6].mean()]))
            u,w=jk(slopes,z)
            print('fit |slip|, signed from L=8,16,24',fmt(u))
            print('SE',fmt(w),flush=True)
            results.append(z)
    for i,j in [(1,0),(3,2),(2,0),(3,1)]:
        v,se=jk(lambda z:slopes(z[:,0])-slopes(z[:,1]),np.stack([results[i],results[j]],axis=1))
        print('contrast',i,j,fmt(v),'SE',fmt(se))
