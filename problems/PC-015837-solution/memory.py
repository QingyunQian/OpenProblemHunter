# SPDX-License-Identifier: Apache-2.0
"""Enclose finite-lag return scores for the smooth map with Arb."""
import os,sys
import flint
from flint import arb
from pathlib import Path
import struct
import numpy as np
T=2048
M=8192
B=2560
NB=B//8
WIDTH=4+4*NB
SCALE=10**10
base=Path(__file__).resolve().parent

def lag(v):
    i,j=struct.unpack('<HH',v[:4])
    return abs((i%T)-(j%T))
def uniform(x):
    u=int.from_bytes(x,'little')
    return arb(2*u+1,1)/(1<<(B+1))
def score(v,N,K):
    # Integer score rounded up. Use the maximum for any unresolved comparison.
    n=lag(v)
    old=flint.ctx.prec
    try:
        flint.ctx.prec=192+(n*11//10)
        a=arb(10).sqrt()*10/9
        b=arb(9)/10
        k=arb(K)/1000
        half=arb(1)/2
        pi=arb.pi()
        den=1/(2*pi)
        g=[]
        for i in [4,4+2*NB]:
            r=uniform(v[i:i+NB])
            if not r>0:return SCALE
            angle=2*uniform(v[i+NB:i+2*NB])
            h=(-r.log()/(2*pi*N)).sqrt()
            g.extend([h*angle.cos_pi(),h*angle.sin_pi()])
        u=a*g[0]
        d=b*g[1]
        m=g[2]/a-d/20
        l=g[3]/b-u/20
        t=half.sqrt()
        x,y,p,q=t*(u+d),t*(u-d),t*(m+l),t*(m-l)
        if any(abs(w)>half for w in (x,y,p,q)):return 0
        if not all(abs(w)<half for w in (x,y,p,q)):return SCALE
        for j in range(n):
            x+=p
            y-=q
            h=(2*(x+y)).sin_pi()/10
            p+=den*(h-k*(2*x).sin_pi())
            q+=den*(h-(2*y).sin_pi()/10)
        vals=[]
        for w in (x,y,p,q):
            if not w.is_finite():return SCALE
            f=(w+half).floor().unique_fmpz()
            if f is None:return SCALE
            vals.append(w-f)
        x,y,p,q=vals
        u=x+y
        d=x-y
        m=p+q+d/20
        l=p-q+u/20
        z=(-N*pi*((u/a)**2+(d/b)**2+(a*m)**2+(b*l)**2)).exp()
        if not z.is_finite():return SCALE
        num=(SCALE*z.upper()).ceil().unique_fmpz()
        if num is None:return SCALE
        assert num>=0
        return min(int(num),SCALE)
    finally:
        flint.ctx.prec=old

def generate():
    # Public simulation inputs, independently generated for this experiment.
    with open('draws.bin','xb') as f:f.write(os.urandom(M*WIDTH))

def run(N,K):
    data=Path('draws.bin').read_bytes()
    assert len(data)==M*WIDTH and N in (42,126) and K in (280,290)
    with open('return%d-%d.dat'%(N,K),'x') as f:
        print('# lag upper_score_units_of_1e-10',file=f)
        for i in range(M):
            v=data[i*WIDTH:(i+1)*WIDTH]
            print(lag(v),score(v,N,K),file=f)
            if i%32==31:f.flush()
if __name__=='__main__':
    if sys.argv[1]=='draw':generate()
    else:run(*map(int,sys.argv[1:]))
