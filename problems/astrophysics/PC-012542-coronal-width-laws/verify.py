"""PC-12542. Interval bounds for the digitized width histograms and a transverse projection check."""
import numpy as np
from pathlib import Path
import sys

def analyze(path):
    data=Path(path).read_text()
    if len(sys.argv)>1:
        from extract import counts
        assert counts(sys.argv[1]).strip()==data.strip()
    curves={}
    print('A grid N mean[min,max] median[min,max] q90[min,max] (Mm)')
    for line in data.splitlines():
        a,g,lo,hi,*c=line.split()
        bins=np.linspace(float(lo),float(hi),21)
        c=np.array(c,int)
        assert len(c)==20
        # pad endpoints well beyond measured SVG rounding
        L=np.maximum(0,bins[:-1]-.001)
        H=bins[1:]+.001
        curves[a,g]=(c.cumsum()/c.sum(),L,H)
        def q(p):
            i=np.searchsorted(c.cumsum()/c.sum(),p)
            return L[i],H[i]
        print(a,g,c.sum(),*np.round([L@c/c.sum(),H@c/c.sum(),*q(.5),*q(.9)],4))
    for a in ['171','193','211']:
        print('wavelength',a)
        for g,h,z in [('LR','MR',.4),('MR','HR',.5),('LR','HR',.2)]:
            c,L,H=curves[a,g]
            d,l,r=curves[a,h]
            e=np.unique(np.r_[0,c,d])
            p=(e[1:]+e[:-1])/2
            i=np.searchsorted(c,p)
            j=np.searchsorted(d,p)
            w=np.diff(e)
            def W(scale):
                low=np.maximum(0,np.maximum(scale*L[i]-r[j],l[j]-scale*H[i]))
                high=np.maximum(abs(scale*L[i]-r[j]),abs(l[j]-scale*H[i]))
                return w@low,w@high
            # Fraction of ordered quantile ranks with smaller fine-grid widths
            shrink=w@(L[i]>r[j])
            grow=w@(H[i]<l[j])
            print(g,h,'W1 physical bounds, cell-scaling bounds, shrink/grow lower fractions',
                  *np.round([*W(1),*W(z),shrink,grow],5))
        # Exact homothetic equality requires one scale passing every rank
        c,L,H=curves[a,'MR']
        d,l,r=curves[a,'HR']
        e=np.unique(np.r_[0,c,d])
        i=np.searchsorted(c,(e[1:]+e[:-1])/2)
        j=np.searchsorted(d,(e[1:]+e[:-1])/2)
        nonzero=L[i]>0
        print('MR to HR scale lower and upper necessary',round(np.max(l[j]/H[i]),5),
              round(np.min(r[j[nonzero]]/L[i[nonzero]]),5))

        central=(e[:-1]<.9)&(e[1:]>.1)
        nz=central&nonzero
        print('central scale requirements',round(np.max(l[j[central]]/H[i[central]]),5),
              round(np.min(r[j[nz]]/L[i[nz]]),5))

def project():
    # z is the common loop-axis coordinate, y is line of sight.
    # At every z the three time-integrated deposition mechanisms are Gaussian.
    print('view angle, sigma before and after beam by direct images, quadrature prediction (Mm)')
    v=np.arange(-2,2+.0001,.00625)
    X,Y=np.meshgrid(v,v)
    A=np.diag([.035**2,.020**2])
    C=np.diag([.13**2,.042**2])
    B=np.array([[.07**2,.004],[.004,.16**2]])
    S=A+B+C
    sig=.08
    for theta in (0,30,60,90,120,150):
        t=np.deg2rad(theta)
        R=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
        U=R@S@R.T
        W=np.linalg.inv(U)
        p=np.exp(-.5*(W[0,0]*X**2+2*W[0,1]*X*Y+W[1,1]*Y**2)).sum(0)
        # centered convolution, v[320] is numerically zero
        h=np.convolve(p,np.exp(-.5*(v/sig)**2),mode='same')
        def std(p):
            x=v-v@p/p.sum()
            return np.sqrt((x*x)@p/p.sum())
        pred=np.sqrt(U[0,0]+sig**2)
        print(theta,*np.round([std(p),std(h),pred],7))
        assert abs(std(h)-pred)<1.e-8
    # Exact same integrated covariance for any positive fractional split.
    assert np.linalg.eigvalsh(B).min()>0 and np.allclose(A+.4*(B+C)+.6*(B+C),S)

if __name__=='__main__':
    analyze(Path(__file__).with_name('table.dat'))
    project()


def audit():
    rng=np.random.default_rng(12542)
    rows={}
    for line in Path(__file__).with_name('table.dat').read_text().splitlines():
        a,g,lo,hi,*c=line.split()
        rows[a,g]=np.linspace(float(lo),float(hi),21),np.array(c,int)
    for a in ['171','193','211']:
        A,x=rows[a,'MR']
        B,y=rows[a,'HR']
        # Equal mixture of densities uniform in each of the original histogram bins.
        def law(E):
            def cdf(G,z):
                return np.interp(E,G,np.r_[0,z.cumsum()/z.sum()])
            f=(cdf(A,x)+cdf(B,y))/2
            v=np.diff(f)
            v[0]+=f[0];v[-1]+=1-f[-1]
            assert abs(v.sum()-1)<1.e-10
            return v
        def diagnostic(block):
            def draw(E,num):
                n,r=divmod(num,block)
                units=block*rng.multinomial(n,law(E),size=20000)
                if r:units+=r*rng.multinomial(1,law(E),size=len(units))
                return units.cumsum(1)
            cx=draw(A,x.sum())
            cy=draw(B,y.sum())
            # Ranks compared on all positive-length common cells meeting (0.1,0.9).
            # Lower and upper MR ranks for each HR cell. Strict comparisons by integers.
            lo=np.zeros(len(cx))
            hi=np.full(len(cx),np.inf)
            for j in range(20):
                yl=cy[:,j-1] if j else np.zeros(len(cx),int)
                yh=cy[:,j]
                left=np.maximum(10*yl,y.sum())
                right=np.minimum(10*yh,9*y.sum())
                keep=left<right
                i=(10*y.sum()*cx<=x.sum()*left[:,None]).sum(1)
                k=(10*y.sum()*cx<x.sum()*right[:,None]).sum(1)
                lo[keep]=np.maximum(lo[keep],max(B[j]-.001,0)/(A[i[keep]+1]+.001))
                good=keep&(A[k]>.001)
                hi[good]=np.minimum(hi[good],(B[j+1]+.001)/(A[k[good]]-.001))
            print(a,'cluster size',block,'incompatible fraction',np.mean(lo>hi))
        for block in (1,3,6):
            diagnostic(block)
        # Minimum discrepancy in cumulative probability forced by disjoint intervals.
        for scale in (.5,1.):
            al,ah=scale*np.maximum(A[:-1]-.001,0),scale*(A[1:]+.001)
            bl,bh=np.maximum(B[:-1]-.001,0),B[1:]+.001
            h=np.r_[ah,bh]
            gap=max(max((x[ah<=t].sum()/x.sum()-y[bl<=t].sum()/y.sum()),
                        (y[bh<=t].sum()/y.sum()-x[al<=t].sum()/x.sum())) for t in h)
            print(a,'scale',scale,'CDF gap lower bound',gap)
audit()
