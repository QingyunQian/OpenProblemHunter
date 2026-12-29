"""PC-13824. Synthetic 100 Hz borehole arrays. One CPU thread."""
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
from scipy.stats import binned_statistic

def dot(a,b):
    return np.einsum("ij,ij->i",a,b)

class Array:
    def __init__(self,seed,regional=False):
        g=np.random.default_rng(seed)
        ne,ns=1807,778
        site=np.stack(np.unravel_index(np.arange(778),(28,28)),axis=1)*20+g.uniform(-5,5,(ns,2))
        src=g.uniform(26,494,(ne,2))
        z=g.uniform(1,30,ne)
        dist,j=cKDTree(site).query(src,k=110)
        assert max(dist[:,0])<50
        theta=np.arctan2(*(site[j]-src[:,None]).transpose(2,0,1))
        assert np.diff(np.sort(theta,axis=1),axis=1,append=theta.min(1)[:,None]+2*np.pi).max()<np.pi
        e=np.broadcast_to(np.arange(ne)[:,None],j.shape)
        mask=(g.random(j.shape)<.227)
        e,j=e[mask],j[mask]
        ray=np.column_stack((site[j]-src[e],z[e]))
        length=np.linalg.norm(ray,axis=1)
        ray/=length[:,None]
        tp=length/6
        if regional:
            a=g.uniform(0,2*np.pi,ne)
            ss=g.random(ne)<.5
            dip=np.deg2rad(np.where(ss,80.,40.)+g.uniform(-9,9,ne))
            rake=np.deg2rad(np.where(ss,0.,90.)+g.normal(0,12,ne))
            strike=np.column_stack((np.cos(a),np.sin(a),0*a))
            down=np.column_stack((-np.sin(a)*np.cos(dip),np.cos(a)*np.cos(dip),np.sin(dip)))
            normal=np.cross(strike,down)
            slip=np.cos(rake[:,None])*strike+np.sin(rake[:,None])*down
        else:
            mat=Rotation.random(ne,random_state=g).as_matrix()
            slip,normal=mat[:,:,0],mat[:,:,1]
        R=2*dot(ray,slip[e])*dot(ray,normal[e])
        noise=10**g.normal(-5.65,.32,len(e))
        # Distribution of sample SD of 100 normal pre-pick acceleration samples.
        pre=noise*np.sqrt(g.chisquare(99,len(e))/99)
        keep=(abs(R)>=.1)&(np.log10(tp)>.1)&(np.log10(tp)<1.3)&(pre<=1e-5)
        self.e,self.j=e[keep],j[keep]
        e,j=self.e,self.j
        self.ray,self.R,self.tp,self.noise,self.pre=ray[keep],R[keep],tp[keep],noise[keep],pre[keep]
        self.axis=g.normal(size=(ne,3))
        self.axis/=np.linalg.norm(self.axis,axis=1)[:,None]
        self.ia=g.normal(size=self.ray.shape)
        self.ia/=np.linalg.norm(self.ia,axis=1)[:,None]
        self.half=g.integers(2,size=len(e))
        self.slip=slip
        self.normal=normal
        self.E=g.normal(size=ne)[e]
        self.S=g.normal(size=ns)[j]
        self.res=g.normal(size=len(e))
        self.freq=g.uniform(9,25,len(e))
        self.phase=g.uniform(-np.pi,np.pi,len(e))
        self.white=g.normal(size=(len(e),10))
    def run(self,degrees,kind='source',gain=1.,error=.345,threshold=np.sqrt(10.),ridge=(1.38,1.97)):
        r=self.ray
        s,n=self.slip[self.e],self.normal[self.e]
        if kind=='slip':
            rot=Rotation.from_rotvec(n*np.deg2rad(degrees)*np.sign(self.axis[self.e,0,None]))
        else:
            axis=self.ia if kind=='path' else self.axis[self.e]
            rot=Rotation.from_rotvec(axis*np.deg2rad(degrees))
        a=2*dot(rot.apply(s),r)*dot(rot.apply(n),r)
        x=abs(self.R)
        amp=.022*gain*(self.tp/5)**(-2.8)*10**(.372*self.E+.22*self.S+error*self.res)
        t=.01*np.arange(10)
        carrier=np.sin((2*np.pi*self.freq[:,None])*t+self.phase[:,None])
        pulse=t*carrier
        norm=abs(pulse)@t/(t@t)
        w=(a*amp/norm)[:,None]*pulse+self.noise[:,None]*self.white
        B=abs(w)@t/(t@t)
        use=(w.std(1)>=threshold*self.pre)
        e,j=self.e[use],self.j[use]
        logt=np.log10(self.tp[use])
        cuts=np.arange(.10,1.301,.04)
        f=binned_statistic(logt,np.log10(B[use]),statistic='median',bins=cuts)[0]
        g=np.isfinite(f)
        y=np.log10(B[use])-np.interp(logt,((cuts[1:]+cuts[:-1])/2)[g],f[g])
        xx=np.log10(x[use])
        simple=np.cov(y,xx,ddof=0)[0,1]/xx.var()
        from scipy.sparse import coo_matrix, diags
        from scipy.sparse.linalg import cg
        # Directly solve both sets of penalized normal equations and the two unpenalized columns.
        nn=len(e)
        idx=np.arange(nn)
        model=coo_matrix((np.hstack((np.ones(nn),xx,np.ones(2*nn))),
                         (np.tile(idx,4),np.hstack((np.zeros(nn,int),np.ones(nn,int),e+2,j+1809)))),
                         shape=(nn,2587)).tocsr()
        G=model.T@model+diags(np.r_[0.,0.,np.full(1807,ridge[0]**2),np.full(778,ridge[1]**2)])
        h,flag=cg(G,model.T@y,rtol=1.e-11,M=diags(1/G.diagonal()))
        assert flag==0
        m,c=h[:2];Ev=h[2:1809];site=h[1809:]
        res=y-model@h
        assert abs(xx@res)/len(xx)<1e-8
        # Coherence of azimuthal residuals within an event. Pair halves independently.
        grad=2*(dot(n,r)[:,None]*np.cross(s,r)+dot(s,r)[:,None]*np.cross(n,r))
        grad=grad[use]*np.sign(self.R[use,None])
        v=grad*res[:,None]
        def sums(mask):
            return np.stack([np.bincount(e[mask],col[mask],minlength=1807) for col in v.T])
        Va,Vb=[sums(self.half[use]==i) for i in range(2)]
        coherence=np.sum(Va*Vb)/np.sqrt(np.sum(Va*Va)*np.sum(Vb*Vb))
        # Fraction of sign changes in the *initial* first-motion field (no pick error).
        return np.array([use.sum(),use.mean(),simple,c,y.std(),res.std(),Ev.std(),site.std(),
                         (a[use]*self.R[use]<0).mean(),coherence])
def show(z):
    return ' '.join('%.5f'%x for x in z)

def report(rows,names):
    for name,v in zip(names,np.transpose(rows,(1,0,2))):
        print(name,show(v.mean(0)),'joint_sd_range',show([v[:,3].std(ddof=1),v[:,3].min(),v[:,3].max()]))
def main():
    print("columns: retained N, fraction, simple, joint, raw SD, residual SD, event SD, site SD, flips, coherent score")
    # Configurations frozen after a pilot with seeds 7211-7213.
    cases=[(0,{}),(15,{}),(20,{}),(23,{}),(25,{}),(27,{}),(30,{}),(40,{}),
           (25,{'kind':'path'}),(25,{'kind':'slip'}),
           (25,{'gain':.4}),(25,{'gain':3.}),(25,{'threshold':0.}),
           (25,{'ridge':(.65,1.15)}),(25,{'ridge':(2.2,2.9)}),(0,{'threshold':0.})]
    names=['%s %s'%(d,kw) for d,kw in cases]
    rows=[]
    for i in range(10):
        a=Array(424105+i)
        rows.append([a.run(d,**kw) for d,kw in cases])
    report(rows,names)
    rows=np.asarray(rows)
    slopes=rows[:,:8,3].mean(0)
    assert (np.diff(slopes)<0).all()
    assert slopes[0]>.75 and slopes[3]>.463 and slopes[5]<.463
    assert np.all(rows[:,4,-1]-rows[:,8,-1]>.16)
    print('angle by linear interpolation at c=.463',
          np.interp(.463,slopes[::-1],[40,30,27,25,23,20,15,0]))
    print('regional dip/rake mixture')
    reg=[]
    for i in range(6):
        a=Array(20133+i,True)
        reg.append([a.run(d) for d in (0,20,25,30)])
    report(reg,['0','20','25','30'])
    print('checks passed')
def validation():
    print("Fresh catalogues at rounded target angle, with matched per-ray comparison.")
    out=[]
    for i in range(8):
        a=Array(8100290+i)
        out.append([a.run(26),a.run(26,kind='path'),a.run(26,kind='slip')])
    report(out,['26 source','26 independent','26 slip'])
    v=np.array(out)
    assert abs(v[:,0,3].mean()-.463)<.025
    assert min(v[:,0,-1])>max(v[:,1,-1])
    print('prediction checks passed')
if __name__=='__main__':
    main()
    validation()
