"""Reproduce mixed return tails by varying access in the slow action.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import subprocess,tempfile,sys,hashlib
import numpy as np

def analyze(folder):
    for eps in ['.00','.01','.02','.04']:
        for width in ['.20','1.0']:
            file=folder/('b'+eps+'-'+width)
            data=np.loadtxt(file)
            print('xi width',eps,width,'SHA256',hashlib.sha256(file.read_bytes()).hexdigest())
            print('n raw FT>0.03 X-missing Y-missing mixed | long-X0 long-Yaway | med Xfrac Yfrac Ygap p2span FTLE nu0 nuHalf nu0run | nu0Yaway/nu0')
            for n in (200,1000,5000,25000,100000):
                D=data[data[:,1]==n]
                m=D[D[:,8]>.03]
                if len(m)==0:
                    print(n,len(D),0)
                    continue
                assert (m[:,4]+m[:,5]<=n).all()
                assert (m[:,13]<=n-m[:,5]).all() and (m[:,14]<=m[:,9]).all()
                assert np.all(m[:,7]<=n*float(eps)/(2*np.pi)+.0001)
                a=(m[:,4]==0); b=(m[:,5]==0)
                x=(m[:,10]*50>=n/2); y=(m[:,13]>=n/2)
                print(n,len(D),len(m),a.sum(),b.sum(),(~a&~b).sum(),'|',x.sum(),y.sum(),'|',
                    np.round(np.median(m[:,[4,5,13,7,8,9,16,10]],axis=0)/[n,n,n,1,1,n/50,n/50,n/50],4),
                    '|',round(m[:,14].sum()/max(1,m[:,9].sum()),4))
                if n in (1000,25000) and len(m)>2:
                    print('  with >= half at nu0, >= half outside Y, >= half in one nu0 run outside any requirement on Y, both conditions Y gap and nu0 run',np.sum(m[:,9]*50>=n/2),np.sum(m[:,5]<=n/2),x.sum(),(x&y).sum())
                    print('  90% Y-gap and transverse availability, frequent X, p2 span>.1 among nu0 runs >=half',
                        np.sum((m[:,13]>=.9*n)&(m[:,4]>0)),np.sum(m[:,4]>=n*.04),np.sum(x&(m[:,7]>.1)))
                if n in (1000,25000) and len(m)>2:
                    print('  survival counts, FT>0.01, FT>0.06 and raw long-X0, long-Yaway',
                        np.sum(D[:,8]>.01),np.sum(D[:,8]>.06),np.sum(D[:,10]*50>=n/2),np.sum(D[:,13]>=n/2))
    A,B=[np.loadtxt(folder/('b.00-'+w)) for w in ('.20','1.0')]
    assert np.array_equal(A[:,:11],B[:,:11]) and np.array_equal(A[:,12:],B[:,12:])
    print('PASS')
if len(sys.argv)==2:
    analyze(Path(sys.argv[1]))
else:
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp)
        subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off',str(Path(__file__).with_name('map.cpp')),'-o',str(d/'map')],check=True)
        for e in ['.00','.01','.02','.04']:
            for w in ['.20','1.0']:
                with (d/('b'+e+'-'+w)).open('wb') as f:
                    subprocess.run([str(d/'map'),e,w,'-.25','3000000','3525'],stdout=f,check=True)
        analyze(d)
# Geometric entrance flux to X per unit axial action.
# Average over the independent drifted angles by a periodic midpoint rule.
for n in [256,1024]:
    v=np.sin(2*np.pi*(np.arange(n)+.5)/n)
    for xi in [0.,.01,.02,.04]:
        inc=np.abs((1.75*v[:,None]+xi*v[None,:])/(2*np.pi))
        prob=np.minimum(inc,.08).mean()
        bound=(1.75+xi)/(2*n)
        print('flux mesh xi integral error-bound',n,xi,prob,bound)
        if xi==0:
            h=1.75/(2*np.pi)
            a=np.arcsin(.08/h)
            exact=2/np.pi*(h*(1-np.cos(a))+.08*(np.pi/2-a))
            assert abs(exact-prob)<=bound
