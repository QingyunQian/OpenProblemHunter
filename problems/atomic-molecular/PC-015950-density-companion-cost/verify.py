"""Figure audit and separable density completions for PC-15950. SPDX-License-Identifier: Apache-2.0"""
import math
from pathlib import Path
import numpy as np
from scipy.stats import norm
np.set_printoptions(suppress=True,precision=7)
# Approximate figure coordinates read from page 18 of arXiv:1510.00621,
# in the plot's own y-up vector coordinate system.
# Panel b vertical bars at the only three marked uncertainties.
bars=np.array([[3601.26,1704.37,2154.14],[3867.83,1815.93,2079.15],[4132.62,1795,2004.22]])
# Panel a, three nearby thick-line knots (not the end caps of error bars)
solid=np.array([[958.,1385.],[1519.,925.5],[2076.,748.]])
# Dashed central curve near respective abscissae. Last segment ends at 1944.
dashed=np.array([[970.46,810.10],[1528.,396.97]])
def validate_pdf(pdf):
    import subprocess,hashlib,tempfile,xml.etree.ElementTree as ET
    assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest()=='bf5194b7c9036eb196a63324798aa5660c3f75cac2210d451a119fd96223354d'
    with tempfile.TemporaryDirectory() as tmp:
        fn=Path(tmp)/'fig.svg'
        subprocess.run(['pdftocairo','-f','18','-l','18','-svg',str(pdf),str(fn)],check=True)
        lines=[e.attrib['d'].split() for e in ET.parse(fn).iter() if 'stroke-width' in e.attrib]
        points=np.array([[float(u[i+1]),float(u[i+2])] for u in lines for i,s in enumerate(u) if s in ('L','M')])
        for x,l,h in bars:
            for y in (l,h):assert np.min(np.linalg.norm(points-[x,y],axis=1))<.05
        for xy in solid:assert np.min(np.linalg.norm(points-xy,axis=1))<4
        for xy in dashed:
            lengths=[]
            for u in lines:
                if len(u)!=6 or u[3]!='L':continue
                a=np.array(u[1:3],float);v=np.array(u[4:6],float)-a
                if v@v>0:lengths.append(np.linalg.norm(a+np.clip((xy-a)@v/(v@v),0,1)*v-xy))
            assert min(lengths)<.1
        print('all figure controls matched')
def mcost(d):
    return d*d/(4*(1-d))
def slope(m):
    return (np.sqrt(1+m)-np.sqrt(m))**2
def bench():
    x,l,h=bars.T
    k=(x-3334.69)*6/(4400.97-3334.69)
    D=((h+l)/2-1660.82)*.004/(2084.39-1660.82)
    se=(h-l)*.002/(2084.39-1660.82)
    A=(solid[:,1]-287.16)*.01/(2243.05-287.16)
    B=(dashed[:,1]-287.16)*.01/(2243.05-287.16)
    print('k, excess, assigned se, z, excess - 2se, A')
    print(np.array([k,D,se,D/se,D-2*se,A]).T)
    print('Bonferroni threshold for three one-sided 95% tests',norm.isf(.05/3))
    print('panel A: k, A, B, A/B, lower S0 via physicality, lower mcost for S0<=1')
    for i in range(2):
        a,b=A[i],B[i]
        print(k[i],a,b,a/b,(a-b)/math.sqrt(b),mcost(math.sqrt(a)-math.sqrt(b)))
        for S0 in [.25,.5,1.]:
            c,n=np.sqrt([a,b])/S0
            print('S0, c, n, d, m*',np.array([S0,c,n,c-n,mcost(c-n)]))
            complete(n,c)
    print('threshold sensitivity solely from positive panel-b D and A (not a new error model)')
    for i in range(3):
        print(k[i], 'tolerable decrease in A at fixed B as fraction A, from panel-b D',D[i]/A[i])
def complete(n,c):
    # [a,c,b,d] = [outside target, outside companion, inside target, inside companion].
    # Quadratures have vacuum variance 1/2.
    w=1+n-c
    assert 0<w<=1
    m=mcost(c-n)
    assert abs(slope(m)-w)<1e-12
    I=np.eye(2);Z=np.diag([1.,-1.])
    T=np.block([[(m+.5)*I,-np.sqrt(m*(m+1))*Z],[-np.sqrt(m*(m+1))*Z,(m+.5)*I]])
    J=np.kron(np.eye(4),np.array([[0,1.],[-1.,0]]))
    zero=np.zeros((2,2))
    R=np.vstack([I,zero,Z,zero])
    V=np.kron(I,T)+c*R@R.T
    Q=np.kron(I,np.hstack((I,Z)))
    assert np.allclose(Q@J@Q.T,0)
    assert np.allclose(Q@V@Q.T,np.block([[(1+n)*I,c*Z],[c*Z,(1+n)*I]]))
    for signs in ([1]*8,[1]*4+[1,-1,1,-1]):
        E=np.diag(signs)
        assert np.linalg.eigvalsh(E@V@E+1j*J/2).min()>-1.e-10
    assert np.isclose((V[0,0]+V[1,1]-1)/2,m+c)
def general():
    rng=np.random.default_rng(937492)
    for j in range(1,101):
        B=rng.normal(size=(10,10))
        R=B@B.T+np.eye(10)*.01
        e=.5*np.linalg.eigvalsh(R).min()
        S=np.linalg.cholesky(R-e*np.eye(10))
        assert np.allclose(R,e*np.eye(10)+S@S.T)
    # normalized stationary two-port example
    for n0,g in [(0,.5),(.05,.5),(.2,.4)]:
        n=n0+(2*n0+1)*g
        c=(2*n0+1)*np.sqrt(g*(g+1))
        inferred=np.sqrt((2*n+1)**2-4*c*c)-1
        assert np.isclose(inferred,2*n0)
        print('thermal seed, gain, occupation, |correlation|, c-n',n0,g,n,c,c-n)
        complete(n,c)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:validate_pdf(sys.argv[1])
    bench()
    general()
    print('PASS')
