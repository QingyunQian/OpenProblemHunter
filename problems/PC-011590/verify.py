"""Single raster.  Model E in the text.  Only the score function sees the target."""
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter

n, m, electrons = 24, 10, 100000.
x, y = np.indices((n, n))
a, b = np.indices((m, m)) - 5
locations = [(i, j) for i in range(0, n, 3) for j in range(0, n, 3)]
ix = np.array([((i+a) % n)*n + (j+b) % n for i, j in locations])
p = np.exp(-((a+.5)**2+(b+.5)**2)/17 + 1j*(.16*a*a+.11*b*b+.06*a*b))
p = p / np.linalg.norm(p)
dark = 1.5
inc = np.zeros((len(ix), n*n))
np.put_along_axis(inc, ix.reshape(len(ix), -1), (abs(p)**2).ravel()[None, :], 1)
inc = inc.reshape(-1,n,n)*n**2/len(ix)
past = np.cumsum(inc, axis=0)-inc
freq = np.fft.fftfreq(n)
hf = np.hypot(freq[:,None],freq[None,:]) >= .32

def phantom():
    rng = np.random.default_rng(604)
    z = gaussian_filter(rng.normal(size=x.shape), .50, mode="wrap")
    z += .6*np.cos(2*np.pi*(8*x+5*y)/n) * (x > 11)
    z += .56*((x-9)**2+(y-14)**2 < 39)
    return ((z-z.mean())*.16/z.std()).ravel()

def damage(k, tau=.5, spreading=1.):
    dose = past+tau*inc
    eff = .50*dose+.50*gaussian_filter(dose, (0, spreading, spreading), mode="wrap")
    at = np.take_along_axis(eff.reshape(len(ix),n*n),ix.reshape(len(ix),-1),1)
    return np.exp(-k*at.reshape(ix.shape))

def fft(z):
    return np.fft.fft2(z,norm="ortho")

def forward(phi, d):
    obj = p*np.exp(1j*d*phi[ix])
    z = fft(obj)
    return obj,z,electrons*abs(z)**2+dark

def fit(counts,d,check=False):
    root = np.sqrt(counts+.375)
    def objective(v):
        phi = v-v.mean()
        obj,z,mu = forward(phi,d)
        sq = np.sqrt(mu+.375)
        r = sq-root
        back = np.fft.ifft2(z*(r/sq),norm="ortho")
        chain = 2*electrons*d*np.imag(obj.conj()*back)
        g = np.bincount(ix.ravel(),weights=chain.ravel(),minlength=n*n)
        return np.sum(r*r),g-g.mean()
    if check:
        v = .12*np.cos(np.arange(n*n))
        h = np.sin(np.arange(n*n)*.72)
        diff = (objective(v+1.e-6*h)[0]-objective(v-1.e-6*h)[0])/2.e-6
        exact = objective(v)[1]@h
        if abs(diff-exact)>1.e-6*(1+abs(exact)):
            raise ArithmeticError("adjoint")
        print("central derivative agrees within 1e-6*(1+abs(derivative))")
    res = minimize(objective,np.zeros(n*n),jac=True,method="L-BFGS-B",
                   options={"maxiter":320,"ftol":1.e-12,"gtol":1.e-6})
    if not res.success:
        raise ArithmeticError(res.message)
    return res.x-res.x.mean()

def scores(phi,target):
    # Relative RMS, then oracle scalar-corrected RMS and high-band cosine.
    a1,b1 = [fft(f.reshape(n,n))[hf] for f in (phi,target)]
    cosine = np.vdot(a1,b1).real/np.linalg.norm(a1)/np.linalg.norm(b1)
    gain = phi@target/(phi@phi)
    return np.array([np.linalg.norm(phi-target)/np.linalg.norm(target),
                     np.linalg.norm(gain*phi-target)/np.linalg.norm(target),cosine])

def run():
    truth = phantom()
    static = damage(0.)
    model = damage(2.)
    # Generate a different forward process using four subframes and broader spread.
    mixed = [damage(1.8,tau,1.4) for tau in [.125,.375,.625,.875]]
    for label,sub in [("matched",[model]),("mismatch",mixed),("no_damage",[static])]:
        mu = np.mean([forward(truth,d)[2] for d in sub],axis=0)
        if np.max(abs(mu.sum(axis=(1,2))-electrons-dark*m*m))>1.e-6:
            raise ArithmeticError("normalization")
        out = []
        for seed in range(12):
            counts = np.random.default_rng(72600+seed).poisson(mu)
            out.append([scores(fit(counts,d,seed==0 and label=="matched" and j==1),truth)
                        for j,d in enumerate((static,model))])
        out = np.array(out)
        print(label,"means relRMS oracleRMS highCos")
        for row in out.mean(axis=0):
            print(" ".join("%.5f"%v for v in row))
        diff = (out[:,0,:]-out[:,1,:])*[1.,1.,-1.]
        print("wins",*(diff>0).sum(axis=0))
        print("minimum paired improvements",*("%.5f"%v for v in diff.min(axis=0)))

if __name__=="__main__":
    run()

def choose():
    truth = phantom()
    grid = [0.,1.,1.5,2.,2.5]
    for label, sub in [("mismatch",[damage(1.8,t,1.4) for t in [.125,.375,.625,.875]]),
                       ("no_damage",[damage(0.)])]:
        mu = np.mean([forward(truth,d)[2] for d in sub],axis=0)
        choices, out = [], []
        for seed in range(12):
            counts = np.random.default_rng(72600+seed).poisson(mu)
            train = np.random.default_rng(93100+seed).binomial(counts,.8)
            hold = counts-train
            def risk(k):
                d = damage(k)
                # Restore expected intensity scale for the approximate square-root fit.
                pred = .2*forward(fit(train/.8,d),d)[2]
                return np.sum(pred-hold*np.log(pred))
            k = min(grid,key=risk)
            choices.append(k)
            out.append(scores(fit(counts,damage(k)),truth))
        print("thinning",label,choices)
        print("mean refit"," ".join("%.5f"%v for v in np.mean(out,axis=0)))

if __name__=="__main__":
    choose()
