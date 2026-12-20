"""Regression checks. Analytic examples here do not use LP output in the proof."""
from roof import certificate, F
import numpy as np

def W(d,a,b):
    return np.roll(np.eye(d),a,axis=0)*np.exp(2j*np.pi*b*np.arange(d)/d)

def entropy(v):
    x = np.array([a for a in v if a>1e-15])
    return -np.dot(x,np.log2(x))

def spectrum(d,labels,z):
    M = sum(t*W(d,*w) for t,w in zip(z,labels))/np.sqrt(d)
    return np.linalg.eigvalsh(M@M.conj().T)

def twirl_check(d,labels,z):
    bell = np.array([W(d,*w).T.ravel() for w in labels])/np.sqrt(d)
    psi = z @ bell
    rho = 0
    for a in range(d):
        for b in range(d):
            U = W(d,a,b)
            v = np.kron(U.conj(),U)@psi
            rho += np.outer(v,v.conj())/(d*d)
    assert np.max(abs(rho-bell.T@np.diag(abs(z)**2)@bell.conj()))<2e-13

def triangle():
    labels = [(0,0),(1,0),(0,1)]
    for p in [[F(1,3)]*3,[F(2,5),F(1,3),F(4,15)],[F(1,2),F(1,2),F(0)]]:
        q = np.array(p,float)
        a,b,c = q**1.5
        z = np.sqrt(q).astype(complex)
        z[1] *= np.exp(1j*np.arccos(np.clip((c*c-a*a-b*b)/(2*a*b),-1,1))/3)
        z[2] *= np.exp(1j*np.angle(-z[0]**3-z[1]**3)/3)
        x = np.sqrt(max(0,(1-2*q@q)/3))
        spec = spectrum(3,labels,z)
        assert np.allclose(spec,[0,(1-x)/2,(1+x)/2],atol=2e-13,rtol=0)
        twirl_check(3,labels,z)
        print("triangle",tuple(map(str,p)),"bits %.12f"%entropy(spec))
    return labels

def edges():
    for r in range(2,13):
        d = r if r>2 else 6
        cs = np.cos(2*np.pi*np.arange(r)/r)
        vals = []
        for t in np.linspace(0,1,201):
            y = 2*np.sqrt(t*(1-t))
            eig = np.repeat((1-y*cs)/d,d//r)
            vals.append(entropy(eig))
            spec = spectrum(d,[(0,0),(0,d//r)],[np.sqrt(t),-np.sqrt(1-t)])
            assert max(abs(spec-np.sort(eig)))<2e-13
        if r!=3:
            assert min(np.diff(vals,n=2))>-2e-12
        else:
            assert min(np.diff(vals,n=2))<-1e-6
    print("relative orders 2..12, edge spectra + curvature exception at 3 checked")

def lp_checks(labels):
    for d,l,p,N in [(3,labels,["2/5","1/3","4/15"],2),
                    (4,[(0,0),(0,1)],["1/2"]*2,7),
                    (3,[(0,0),(0,1)],["7/10","3/10"],6),
                    (5,[(0,0),(0,1)],["1/100000000","99999999/100000000"],4)]:
        num,y,E,L,U = certificate(d,l,p,N)
        print("d",d,"p",p,"grid",N,"orbits",num,"enclosure [%.12f, %.12f]"%(float(L),float(U)))
        print("rational endpoints",str(L),str(U))
        print("LP dual",list(map(str,y)))
        assert [sum(w*q[i] for w,q,_,_ in E) for i in range(len(l))]==list(map(F,p))
        for w,q,c,r in E:
            z = np.array([complex(*t) for t in r])
            z /= np.linalg.norm(z)
            twirl_check(d,l,z)
            assert abs(entropy(spectrum(d,l,z))-float(c))<1e-11
            print("seed",r,"weight",str(w))
        if d==4:
            assert L<=F(3,2)<=U and U-F(3,2)<F(1,10**12)
        if d==3 and len(l)==3:
            x = np.sqrt((1-2*sum(float(t)**2 for t in map(F,p)))/3)
            assert L<=entropy([(1+x)/2,(1-x)/2])<=U

if __name__=="__main__":
    labels = triangle()
    edges()
    lp_checks(labels)
