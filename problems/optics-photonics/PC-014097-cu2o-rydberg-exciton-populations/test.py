from pathlib import Path
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 exec(compile(Path("verify_all.py").read_text().split("scenarios = [")[0],"verify_all.py","exec"))
for K in (Ku_nom,Ks_nom):
 A=K/BETA_EXP[:,None]
 B=A/np.linalg.norm(A,axis=0)
 w,_=nnls(B,np.ones(10),maxiter=5000)
 z=B@w
 r=1-z
 print("rms",np.linalg.norm(r)/np.sqrt(10),"polar defect",max(B.T@r),"orthogonality",r@z)
 print("residuals",r)
 if K.min()>0:
    slope=np.polyfit(np.log(NS_PROBE),np.log(K),1)[0]
    t=K[-1]/K[0]
    print("slopes",np.sum(slope>5),max(slope),"ratio",t.max(),st20[t.argmax()],t[st20.index((9,2,"ryd"))])
 if B.min()>0:
    q=r-max(0.,max((B.T@r)/B.sum(axis=0)))*np.ones(10)-1.e-10
    assert max(B.T@q)<0
    print("numeric lower rms",q.sum()/np.linalg.norm(q)/np.sqrt(10))
