from search import *
for j in [3,4,5]:
 e,w=np.loadtxt(f'b{j}.txt').T
 s=np.sign(e); x=np.log(np.abs(np.r_[e,w]))
 for h in [200.,1e4]:
  v=minimize(fun,x,jac=True,args=(s,),method='BFGS',options={'gtol':1e-11,'maxiter':4000,'hess_inv0':h*np.eye(len(x))})
  print(j,h,v.nit,-v.fun,abs(v.jac).max(),v.message)
  x=v.x
 e,w=np.exp(x).reshape(2,-1); e*=s
 np.savetxt(f'c{j}.txt',np.c_[e,w])
