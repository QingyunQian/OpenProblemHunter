import numpy as np,sys,time
from hop import relax,move
from sevenkickmodule import kick
s=int(sys.argv[1])
g=np.random.default_rng(s)
p=np.loadtxt('best320.txt')
x=p[:,0]+1j*p[:,1]
x=x[np.argsort(-abs(x))]
best=1e7; T=[.04,.12,.16,.095,.08,.2][s%6]
for k in range(9):
    n=[238,183,238,135,238,304,183,238,183][k]
    z=x.copy()
    a=np.arange(n)
    if k%3==0:
        m=.93*np.sqrt(n)
        h=np.linspace(-1,1,2*int(m)+1)*int(m)
        v=(h[None,:]+(.5+.866025403784j)*h[:,None]).ravel()
        v+=g.random()+1j*g.random()
        v=v[np.argsort(abs(v))[:n]]
        u=abs(v)**2/np.max(abs(v))**2
        zz=v/abs(v)*np.sqrt(1-(1-(1-np.sqrt(1-abs(x[-n])**2))*u)**2)
    elif k%3==1:
        zz=abs(x[-n:][::-1])*np.exp(1j*(np.pi*(3-np.sqrt(5))*a))
    else:
        zz=x[-n:]*np.exp(1j*g.uniform(-.46,.46,n))
    z[-n:]=zz*np.exp(1j*g.uniform(0,6.283))
    q,e,grad,c=relax(np.c_[z.real,z.imag],217,700)
    if e<best:best=e;base=q
print("seed",s,best,flush=True)
p=base;low=best
np.savetxt('best%d.txt'%s,p,fmt='%.17g')
for j in range(170):
    try:
        q=move(p,217,g) if g.random()<.42 else kick(p,217,g,g.integers(0,10))
    except ValueError:continue
    q,e,grad,c=relax(q,217,260)
    if e<best+.045:q,e,grad,c=relax(q,217,750)
    if e<best-1e-7:
        best=e;base=q
        print("result",s,j,best,grad,flush=True)
        np.savetxt("best%d.txt"%s,q,fmt='%.17g')
        if e<356599.63892:break
    if e-low<-T*np.log(g.random()) and e<best+4*T:p=q;low=e
    if j%45==44:
        print("tick",s,j,best,flush=True)
        if low>best+.025:p=base;low=best
