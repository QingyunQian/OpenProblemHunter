# SPDX-License-Identifier: Apache-2.0
import os
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import camb
from scipy.special import spherical_jn

# Barreira Fig.3 centroids. All, high, low. Within each redshift, increasing mass.
p=np.array([[[240,252],[286,264],[346,275],[435,292],
             [328,276],[409,291],[481,322],[617,342],
             [482,321],[574,329],[749,370],[829,420]],
            [[239,446],[282,473],[321,455],[424,443],
             [313,441],[379,427],[423,442],[588,483],
             [456,422],[487,408],[686,393],[670,520]],
            [[245,105],[296,118],[355,119],[423,242],
             [359,143],[465,201],[555,190],[690,252],
             [523,230],[644,281],[797,334],[890,286]]])
b=(p[:,:,0]-241)/215.7+1.
y=(221-p[:,:,1])/130.
dc=1.686
H=.6774
om=.3089
f=.0486
mass=np.tile(1e13*np.geomspace(.7,8.,9)[1::2],3)
def calc(sig):
    pars=camb.CAMBparams()
    pars.set_cosmology(H0=100*H,ombh2=f*(1+sig)*H**2,
                      omch2=(om-f*(1+sig))*H**2,mnu=0.)
    pars.InitPower.set_params(As=2.1e-9,ns=.967)
    pars.WantCls=False
    pars.set_matter_power(redshifts=[0.],kmax=60.)
    r=camb.get_results(pars)
    k,z,pk=r.get_matter_power_spectrum(minkh=.0001,maxkh=42.,npoints=2401)
    k=k[:,None]
    def S(M):
        x=k*(3*M[None,:]/(4*np.pi*2.77536e11*om))**(1/3)
        W=3*spherical_jn(1,x)/x
        return np.trapezoid(k**3*pk[0,:,None]*W**2,np.log(k[:,0]),axis=0)/(2*np.pi**2)
    return S
P=calc(.05)
N=calc(-.05)
def L(v,w):
    return np.log(v/w)/.10
def alpha(S,m):
    return np.log(S(m*.995)/S(m*1.005))/(2*np.log(1.005/.995))

# Linear-response amplitude calibration. Lazeyras et al., Fig. 4 left.
# Rows = full set, high tertile, low tertile. Columns = four mass bins at z=0.5.
fcoords=np.array([[434,405,363,289],[233,238,197,180],[590,538,475,380]])
phi=(497-fcoords)/31.8
bref=(np.array([283,375,498,632])-145)/264.5+1.
from scipy.integrate import quad
def growth(z):
    a=1/(1+z)
    def E(x):return np.sqrt(om/x**3+1-om)
    return E(a)*quad(lambda x:(x*E(x))**-3,0,a)[0]
D=np.repeat(np.array([growth(t)/growth(0) for t in [0.,.5,1.]]),4)
mr=1e13*np.geomspace(1.,8.,9)[1::2]
SF=calc(0.)
norm=.816**2/SF(np.array([4*np.pi/3*8**3*2.77536e11*om]))[0]
def W(S,m,t=.5):
    return np.sqrt(norm*(S(t*m)-S(m)))
def predict(m,ref=mr,t=.5):
    q=.5*L(P(m),N(m))
    r=L(W(P,m,t),W(N,m,t))
    j=L(alpha(P,m),alpha(N,m))
    full=dc*(b[0]-1)*q+j
    A=((phi-phi[0])/(D[4]*W(SF,ref,t))).mean(1)
    delta=A[:,None]/2*D*W(SF,m,t)*r
    return full,delta,A,q,r,j
def rarity(t):return np.sqrt(1+dc*(t-1.))
def err(e):return np.sqrt((e**2).mean(-1))
def slope(t):return np.array([np.polyfit(x,yv,1) for x,yv in zip(b,t)])
np.set_printoptions(precision=3,suppress=True)
full,delta,A,q,r,j=predict(mass)
obs=y-y[0]
proxy=((phi-phi[0])*rarity(bref)).mean(1)[:,None]/rarity(b[0])*r/2
flat=(phi-phi[0]).mean(1)[:,None]*r/2
cp=dc*(b-b[0]+np.array([0.,1.5,-1.5])[:,None])*r
print('PNG bias measurements',phi)
print('D, A',D,A)
print('dlog sigmaM, dlog W, dlog jacobian',q,r,j)
print('normalized W',W(SF,mass))
print('z, M/1e13, b1 [all H L], b_sigma all measured/predicted, H gap measured/predicted, L gap measured/predicted, implied middle gap')
print(np.column_stack((np.repeat([0.,.5,1.],4),mass/1e13,b.T,y[0],full,
                        obs[1],delta[1],obs[2],delta[2],-delta.sum(0))))
print('tertile probability change x100 at sigma=.05',delta*5/3)
print('gap means by z, measured and predicted')
for t in obs,delta,proxy:print(t.reshape(3,3,4).mean(2))
other=np.r_[0:4,8:12]
for tag,v in [('null',0*flat),('flat',flat),('fixed p',cp),('rarity',proxy),('DW',delta)]:
    e=v-obs
    print(tag,'gap rms full, z != .5, absolute rms',err(e),err(e[:,other]),err(full+v-y))
print('linear fits b1 slope, intercept')
for t in y,full+delta,full+proxy:print(slope(t))
print('gap RMS deleting overlap regions',err(np.delete(delta-obs,[3,6,8],axis=1)))
v=obs.copy()
v[1,-2:]=y[1,-2:][::-1]-y[0,-2:]
print('gap RMS swapped last two H bins',err(delta-v))
for f0 in [.25,.75]: print('mass fraction',f0,'gap RMS',err(predict(mass,t=f0)[1]-obs))
for frac in [0.,1.]:
    mshift=mass*(8/.7)**((frac-.5)/4)
    refshift=mr*8**((frac-.5)/4)
    print('mass bin edges',frac,'gap RMS',err(predict(mshift,refshift)[1]-obs))
    print('opposite edges',frac,'gap RMS',err(predict(mshift,mr*mr/refshift)[1]-obs))
assert np.all(delta[1:]*obs[1:]>0) and np.max(err(delta-obs))<.45
assert np.all(q<0) and np.all(r<0) and np.max(err(full-y[0]))<.25

# Alternative with curvature in the standardized concentration response.
def nonlinear(keep=np.arange(4)):
    x=D[4]*W(SF,mr)
    yy=phi[1:]-phi[0]
    p,lnA=np.polyfit(np.log(x[keep]),np.log(abs(yy[:,keep])).T,1)
    v=np.zeros_like(delta)
    v[1:]=np.sign(yy[:,0,None])*np.exp(lnA[:,None])*(D*W(SF,mass))**p[:,None]*r/2
    return p,v
for drop in [-1,0,1,2,3]:
    p0,v=nonlinear(np.where(np.arange(4)!=drop)[0])
    print('power-law calibration, leave out',drop,'powers',p0,'rms',err(v-obs),'absolute rms',err(v+full-y))
    if drop==-1:
        print('gaps',v,'by z',v.reshape(3,3,4).mean(2))
        print('fit slopes and intercepts',slope(v+full),'if conditioned on observed all',slope(v+y[0]))
print('PASS')
