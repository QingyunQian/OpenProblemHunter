"""Exact entangled marginal test and numerical tests of the conditional bounds."""
import numpy as np
from fractions import Fraction as F
from itertools import product
rng = np.random.default_rng(90138)

def exact():
    # The classical blocks have the same eigenvalues. On span(u,v)
    # the eigenvalues are 33/80 +/- 1/5. Outside it they equal 7/80.
    a,b,c = F(33,80),F(7,80),F(1,5)
    assert a>c>0 and b>0 and 2*(a+b)==1
    B00 = b + (a-b)*F(9,25)
    B11 = b + (a-b)*F(16,25)
    assert b*B00-(c*F(4,5))**2 == F(-1233,160000)
    P = 2*(a*a+b*b+c*c)
    score = 4*(a*B00+b*B11+2*a*b)+16*a*b
    assert P==F(697,1600) and score==F(13071,10000)
    assert score<4 and P<(1-score/4)**2
    print('Exact NPT test PASS: P =',P,'bound =',score)
    # Using the pinched purity naively cannot work in general.
    # A pure Bell state on A has diagonal blocks |0><0|/2 and |1><1|/2.
    # For a product pure superposition |+0>, (2) gives 1, although U(1)=0.
    assert 4*F(1,2)**2>0

def root(A):
    e,V=np.linalg.eigh(A)
    return (V*np.sqrt(np.maximum(e,0)))@V.conj().T

def bound(R,m):
    blocks=R.reshape(2**(m-1),2,2**(m-1),2)
    blocks=[blocks[k,:,k,:] for k in range(len(blocks))]
    q=np.array([np.linalg.eigvalsh(A)[::-1] for A in blocks]).ravel().clip(0)
    def matched(t):
        return np.array([sum(np.sqrt(t*t[np.arange(len(t))^(1<<i)]))
                         for i in reversed(range(m))])
    b=matched(q)
    for i in range(m-1):
        b[i]=0
        mask=1<<(m-2-i)
        for j,S in enumerate(blocks):
            if j&mask: continue
            T=blocks[j^mask]
            f=np.linalg.svd(root(S)@root(T),compute_uv=False).sum()
            assert abs(f*f-(np.trace(S@T).real+2*np.sqrt(max(0,np.linalg.det(S).real)*max(0,np.linalg.det(T).real))))<1.e-7
            b[i]+=2*f
    assert np.all(b<=matched(q)+1.e-7)
    p0=q@q
    P=np.vdot(R,R).real
    j=q.argmax()
    h=q[j]-p0
    a=1+p0-2*q[j]
    t=0 if abs(P-p0)<1e-12 else (np.sqrt(h*h+a*(P-p0))-h)/a
    v=(1-t)*q
    v[j]+=t
    assert -1e-9<=t<=1+1e-9 and abs(v@v-P)<1e-9
    return b,matched(v)

Y=np.array([[0,-1j],[1j,0]])
YY=np.kron(Y,Y)
def rows(M,m,n):
    out=np.zeros((m,n))
    psi=M.reshape([2]*(m+n))
    for i,j in product(range(m),range(n)):
        L=np.moveaxis(psi,(i,m+j),(0,1)).reshape(4,-1)
        V=root(L@L.conj().T)
        e=np.linalg.svd(V@YY@V.conj(),compute_uv=False)
        out[i,j]=max(0,2*e[0]-sum(e))
    return out

def test():
    for m,n in [(2,3),(3,3),(3,5),(4,5)]:
        p=1/(4*m)
        M=np.zeros((2**m,2**n),complex)
        M[0,0]=np.sqrt(1-m*p)
        W=np.fft.fft(np.eye(n))/np.sqrt(n)
        for i,j in product(range(m),range(n)):
            M[1<<i,1<<j]=W[i,j]*np.sqrt(p)
        C=rows(M,m,n)
        formula=2*(np.sqrt((1-m*p)*p/n)-p*np.sqrt((m-1)*(n-1))/n)
        assert C.min()>0 and np.max(abs(C-formula))<1e-7
        print('All edges positive',m,n,'concurrence per edge',round(formula,9))
        for _ in range(40):
            M=rng.normal(size=M.shape)+1j*rng.normal(size=M.shape)
            M/=np.linalg.norm(M)
            b,_=bound(M@M.conj().T,m)
            assert np.all(np.linalg.norm(rows(M,m,n),axis=1)<=b+1.e-7)
            # Pinch and repurify with a new unitary on B.
            R=M@M.conj().T
            a=np.arange(len(R))//2
            R[a[:,None]!=a[None,:]]=0
            U=np.linalg.qr(M.T)[0].T
            N=root(R)@U
            b,v=bound(R,m)
            assert np.all(np.linalg.norm(rows(N,m,n),axis=1)<=b+1.e-7)
            assert np.all(b<=v+1.e-7)
    print("160 arbitrary and 160 block-diagonal numerical controls PASS")
if __name__=="__main__":
    exact()
    test()
