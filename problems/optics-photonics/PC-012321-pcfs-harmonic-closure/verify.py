"""Reanalyse Delteil, Buil & Hermier (CC BY 4.0, doi:10.5281/zenodo.18771837).
Run with Python 3, NumPy. SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import hashlib
root=Path(__file__).resolve().parent
if not (root/'raw').is_dir():root=Path.cwd()
raw=root/'raw'
def load(f,h):
    p=raw/(f+'.txt')
    binary=p.read_bytes()
    assert h in [hashlib.md5(s).hexdigest() for s in (binary,binary.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))]
    return np.loadtxt(p)
inputs=[
('Fig5a_PCFS_0p3mW','839d43756ff7907b16473e14dead6fdf'),
('Fig5b_PCFS_1mW','6c5773558962c2f669a5dcb231f5f604'),
('Fig5c_PCFS_2mW','584d60645cffedee5c69f3a3d6b3dd9f'),
('Fig5d_PCFS_4mW','b993e9fd0ff9d28b432f9a765639a0ca')]
def data(f,h):
    a=load(f,h)
    return a[:,0],a[:,1::2],a[:,2::2]
def consistency():
    x,y,s=data(*inputs[1])
    v=np.array([1,-3,4,-4,3,-1])
    k=np.arange(1,len(v))
    c=np.array([2*(v[:-j]@v[j:]) for j in k])*np.exp(.1*k/1.9)
    loc=[np.flatnonzero(np.isclose(x,.1*j)).item() for j in k]
    base=v@v+c@y[loc,2]
    upper=base+abs(c)@(3*s[loc,2]+.02)
    need=-(base+abs(c)@(3*s[loc,2]))/abs(c).sum()
    print("PSD coefficients, nominal, upper, necessary floor",c,base,upper,need)
    assert upper<0 and need>.02
    # A common family for the two viable columns.
    f=np.array([1.,10.])
    for law,a,B,L in [('redraw',.811,2.89,2.153),('OU',.850,2.86,.955)]:
        for m in (1000,10000):
            # Uniform time weighting over each third-decade bin.
            ends=10**np.array([-1/6,1/6])
            t=np.linspace(*ends,m+1)
            t=.5*(t[1:]+t[:-1])
            q=np.exp(-L*f[:,None]*t[None,:])
            z=np.exp(-B*x[:,None,None]**2)
            g=(q+(1-q)*z) if law=='redraw' else z**(1-q)
            pred=np.exp(-a*x[:,None])*g.mean(axis=-1)
            err=abs(y[:,:2]-pred)
            # A monotone integrand in [0,1] has quadrature error at most 1/m.
            print(law,m, 'guaranteed upper on box fraction',
                  ((err+1/m)/(3*s[:,:2]+.02)).max(axis=0))
            assert ((err+1/m)<3*s[:,:2]+.02).all()
def forecast_check():
    x,y,s=data(*inputs[1])
    T2=load('Fig6_coherence_time','0cb095a78a767ec132a378c86b4fb0c1')[1,1]
    base=np.exp(-2*x/T2)
    b=-np.log(.54+.46*np.exp(-3*.25))/.25
    for name,z in [('Gaussian',np.exp(-b*x*x)),('redraw',.54+.46*np.exp(-3*x*x))]:
        v=base*z
        bad=abs(v-y[:,0])>3*s[:,0]+.02
        i=np.flatnonzero(np.isclose(x,1)).item()
        print('withdrawn:',name,sum(bad),len(x),v[i],y[i,0],s[i,0])
        assert sum(bad)==(6 if name=='Gaussian' else 14)
    # Decimal check of the common limiting curve using the original digit strings.
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec=60
        rows=[list(map(D,line.split())) for line in (raw/(inputs[1][0]+'.txt')).read_text().splitlines() if line.strip() and not line.startswith('#')]
        assert len(rows)==27
        for j in [1,3]:
            gaps=[]
            for row in rows:
                d=row[0]
                v=(-D('.80552')*d-D('2.75143')*d*d).exp()
                gaps.append(3*row[j+1]+D('.02')-abs(row[j]-v))
            print('column',j,'limiting curve min slack',min(gaps),'at delay',rows[gaps.index(min(gaps))][0])
            assert min(gaps)>D('.0018')
    q=np.exp(-12*10**(-1/6))
    print('q_max at rate 12',q)
    assert q<.00029
if __name__=='__main__':
    consistency()
    forecast_check()
    print('PASS')
