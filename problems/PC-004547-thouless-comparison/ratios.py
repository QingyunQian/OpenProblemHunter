from verify import *
from modes import envelope
def ratios(a):
    x,_=analyze(a)
    g=envelope(a['tr'],a['frozen'])[1]
    return np.r_[x[:4]/g,x[1:4]/x[0],x[2]/x[5]]
def show_table(f):
    data=dict(np.load(f))
    def avg(w):return {k:(w@v.reshape(20,-1)).reshape(v.shape[1:])for k,v in data.items()}
    a=avg(np.ones(20)/20)
    t=ratios(a)
    h=a["hist"]
    y=h[1:,1]/h[0,1]/(h[1:,0]/h[0,0])
    print(f.stem,"next/first",y.round(3))
    if f.stem=='L12-W0.6':
        print("energy first bins", np.c_[mid[:14], h[2,:14]/h[0,:14]/(h[2,0]/h[0,0])].round(4))
    if not np.isfinite(t[0]):return
    print("paired ratios",t.round(3))
    rng=np.random.default_rng(3411)
    R=np.array([ratios(avg(w)) for w in rng.multinomial(20,np.ones(20)/20,size=250)/20])
    valid=R[np.isfinite(R).all(1)]
    print("valid",len(valid),"q10 q90",np.percentile(valid,[10,90],axis=0).round(3))
if __name__=='__main__':
    for f in sorted(Path('blocks').glob('*.npz')):show_table(f)
