from search import *
e,w=np.loadtxt('c3.txt').T
for n in range(16,23):
 if n>16:
  e=np.r_[e,-1.15*e[-1]];w=np.r_[w,.2*w[-1]]
  e,w=solve(e,w,'trial%d'%n,8000)
 s=np.sign(e); x=np.log(np.abs(np.r_[e,w]*12/e[0]))
 v=minimize(fun,x,jac=True,args=(s,),method='BFGS',options={'gtol':1e-10,'maxiter':6000})
 print(n,v.nit,-v.fun,abs(v.jac).max(),v.message)
 e,w=np.exp(v.x).reshape(2,-1); e*=s
 np.savetxt(f'd{n}.txt',np.c_[e,w])
