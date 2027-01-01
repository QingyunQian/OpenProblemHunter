import numpy as np
from scipy.linalg import expm, logm
from numpy.linalg import eigvalsh
np.set_printoptions(precision=8)
b=1.3
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1])
I=np.eye(2)
tr=np.trace
def entropy(r):
    p=eigvalsh(r)
    return -p[p>1.e-13]@np.log(p[p>1.e-13])
for n in (1,2,3,4):
    h=np.zeros((1,1))
    port=h.copy()
    for i in range(n):
        h=np.kron(h,I)+np.kron(np.eye(2**i),Z)*((i+1)/n)
        port=np.kron(port,I)+np.kron(np.eye(2**i),X)/n
    H=np.kron(I,h)+1.1*np.kron(X,port)+.4*np.kron(Z,np.eye(2**n))
    def test(V,y):
        B=expm(-y*h)
        L=np.kron(V,np.eye(2**n))
        K=L.T@H@L
        M=expm(np.kron(logm(V.T@w@V),np.eye(2**n))-y*K)
        return np.log(tr(M)/tr(B)),L@(M/tr(M))@L.T,B/tr(B)
    for w,V in [(I/2,I),(.5*I+.27*X,I),((I+Z)/2,I[:,:1])]:
        p,r,d=test(V,b)
        m=np.trace(r.reshape(2,2**n,2,2**n),axis1=1,axis2=3)
        e=tr(H@r)-tr(h@d)
        k=1.e-5
        ed=(test(V,b-k)[0]-test(V,b+k)[0])/(2*k)
        se=entropy(r)-entropy(d)
        formula=p-tr((V.T@m@V)@logm(V.T@w@V))+b*e
        assert abs(e-ed)<1.e-8 and abs(se-formula)<1.e-9
    print(n,"bath spins, three sources including rank one passed")
