# SPDX-License-Identifier: Apache-2.0
"""Circular widths and all-step momentum profiles. See the spreading section."""
import numpy as np
from scipy.fft import fft2,ifft2
import sys
from pathlib import Path
import waves
import reduce_data as r
Ns=[98,126,198]

def series(k,n):
    psi,F,H,E=waves.setup(n,k/1000)
    kick=H*H
    z=np.pi*np.arange(n)/n
    q=np.cos(z)**2
    p=np.sin(z)**2
    matq=q[:,None]+q[None,:]
    matp=p[:,None]+p[None,:]
    scale=n*n
    freq=fft2(psi,workers=1)
    for l,h in zip([-1]+waves.steps[:7],waves.steps[:8]):
        width=0.
        prof=np.zeros(n)
        exterior=0.
        for t in range(l+1,h+1):
            if t:
                freq*=F
                psi=ifft2(freq,workers=1,overwrite_x=True)*kick
                freq=fft2(psi,workers=1)
            pos=psi.real**2+psi.imag**2
            mom=(freq.real**2+freq.imag**2)/scale
            width+=((pos*matq).sum()+(mom*matp).sum())/4
            prof+=mom.sum(axis=0)
            exterior+=pos[E[0]].sum()
        w=h-l
        assert abs(prof.sum()/w-1)<2e-9
        yield [k,n,h,width/w,(prof@p)/w,exterior/w,*(prof/w)]

def cosine(n):
    j=np.arange(n)
    g=sum(np.exp(-np.pi*(j+l*n)**2/n) for l in range(-3,4))
    g/=np.linalg.norm(g)
    assert np.linalg.norm(np.fft.fft(g,norm='ortho')-g)<1e-12
    return (g*g)@np.cos(2*np.pi*j/n)

def table(primary):
    out=[]
    for k in r.Ks:
        c=np.loadtxt('spc%d.dat'%k)
        assert c.shape==(24,8)
        data=Path('spq%d.dat'%k).read_text().splitlines()
        assert len(data)==25
        for j,line in enumerate(data[1:]):
            v=np.fromstring(line,sep=' ')
            a,n,m,t=map(int,c[j,:4])
            assert a==k and n==Ns[j//8] and m==32768 and t==waves.steps[j%8]
            assert list(v[:3])==[k,n,t] and len(v)==6+n
            assert abs(v[6:].sum()-1)<2e-9 and np.all(v[6:]>=0)
            assert abs(v[4]-v[6:]@np.sin(np.pi*np.arange(n)/n)**2)<1e-10
            if t:
                ref,=[x for x in primary if x['K']==k and x['N']==n and x['end']==t]
                assert abs(v[5]-ref['Q'])<2e-9
            gamma=cosine(n)
            row=dict(K=k,N=n,end=t,gamma=gamma)
            for i,name in enumerate(['D4','P2']):
                u,z=c[j,4+2*i:6+2*i]
                mean=u/m
                assert 0<=mean<=1 and 0<=v[3+i]<=1
                lo,hi=r.binary(mean,m,256)
                se=((z-u*u/m)/(m-1)/m)**.5
                row.update({name+'C':mean,name+'SE':se,name+'Q':v[3+i],name+'lo':lo,
                    name+'hi':hi,name+'margin':lo-v[3+i],name+'HQ':(1-gamma)/2+gamma*v[3+i],
                    name+'HC':(1-gamma)/2+gamma*mean})
            if t==32768:
                row.update(r.profile(v[6:]))
                row['width8']=ref['fit075']
            out.append(row)
    assert 2*len(out)<=256
    return out

def show(rows):
    print("Full-step spreads | K N D4C D4Q lowerMargin P2C P2Q lowerMargin lambdaFull lambda8")
    for v in rows:
        if v['end']==32768:
            print(v['K'],v['N'],*['%.7f'%v[k] for k in
                ('D4C','D4Q','D4margin','P2C','P2Q','P2margin','fit075','width8')])

if __name__=='__main__':
    k=int(sys.argv[1])
    with open(sys.argv[2],'x') as f:
        print('# K1000 N end D4 P2 outer marginal',file=f)
        for n in Ns:
            for v in series(k,n):
                print(' '.join('%.17g'%u for u in v),file=f,flush=True)
