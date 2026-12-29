import hashlib,tarfile,io,os,urllib.request
from pathlib import Path
from math import sin,pi,sqrt,erfc,asin
import numpy as np
from scipy.stats import chi2
import scipy.linalg as la
if 'ACT_DATA_DIR' in os.environ:
    data=(Path(os.environ['ACT_DATA_DIR'])/'binning_50.tar.gz').read_bytes()
else:
    url='https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_50.tar.gz'
    with urllib.request.urlopen(url,timeout=300) as f:
        data=f.read()
assert hashlib.sha256(data).hexdigest()=='c4289c259b4b6502bef02775926c153aab12580e0690f2641e36c3407bde6e5e'
tar=tarfile.open(fileobj=io.BytesIO(data))
def block(code):
    folder='binning_50/array_bands/'
    label='dr6_pa5_f090xdr6_pa5_f150_'+code
    dat=np.loadtxt(tar.extractfile(folder+label+'.dat'))
    cov=np.load(io.BytesIO(tar.extractfile(folder+'cov_'+label+'.npy').read()),allow_pickle=False)
    assert np.allclose(cov.diagonal(),dat[:,2]**2,rtol=1e-5)
    return dat,cov
(e,C),(b,D),(ee,_),(bb,_)=[block(x) for x in ('EB','BE','EE','BB')]
assert all(np.array_equal(y[:,0],e[:,0]) for y in (b,ee,bb))
ell=e[:,0]
t=ee[:,3]-ee[:,4]+bb[:,3]-bb[:,4]
obs=e[:,1]-b[:,1]
def est(mask):
    A=C[mask][:,mask]
    B=D[mask][:,mask]
    m=t[mask]
    y=obs[mask]
    M=A+B
    v=la.solve(M,m,assume_a='pos')
    v/=v@m
    fit=v@y
    print('bins',len(y),ell[mask][0],ell[mask][-1])
    print('angle',90/pi*asin(fit),'marginal scales and errors for rho=0,-1',
          90/pi*np.array([sqrt(v@A@v),sqrt(v@B@v),sqrt(v@M@v),sqrt(v@A@v)+sqrt(v@B@v)]))
    score=(y-fit*m)@la.solve(M,y-fit*m,assume_a='pos')
    print('resid chi2,dof,p (zero EB-BE cross block)',score,len(y)-1,chi2.sf(score,len(y)-1))
est(ell>0)
est(abs(ell-1850)>75)
est(ell<1800)
est(ell>=1800)
y0=159.813901
scale=2*(841.682387-y0)
endpoints=np.array([[[226.246403,403.583142],[516.672452,675.491091]],
                    [[229.421833,347.855925],[550.517501,677.534684]],
                    [[280.684585,448.589355],[533.131238,686.479335]],
                    [[255.328308,367.993179],[527.880775,653.420284]]])
cen=(endpoints.mean(axis=2)-y0)/scale
sig=(endpoints[:,:,1]-endpoints[:,:,0])/(2*scale)
delta=cen[:,1]-cen[:,0]
for k,z in enumerate(delta):
    print('Fig9',k,np.round(cen[k],6),np.round(sig[k],6),'D',z,'z independent, adverse',z/np.linalg.norm(sig[k]),z/sig[k].sum())
for j in [0,2]:
    u,v=delta[j:j+2]
    print('nested',j,'change',u-v,'delta-Z upper bound if quoted significances apply')
    a=u/2.45
    b=v/3
    print(a,b,abs(u-v)/sqrt(a*a-b*b))
    print('min sigma extra to reach two-sided 5%: larger than',sqrt((v/1.96)**2-b*b))
    print('power leakage',sin(v*pi/90))
    print('same-pair stat if rho=0 on both cuts',abs(u-v)/np.sqrt(np.sum(sig[j]**2)-np.sum(sig[j+1]**2)))
print('local upper p at 3 sigma',erfc(3/sqrt(2)))
for j in [0,2]:
    # Correlation needed between the two cut increments for a 5% shift
    l,r=np.sqrt(sig[j]**2-sig[j+1]**2)
    print('increment sd and correlation boundary at 1.96',l,r,(l*l+r*r-((delta[j]-delta[j+1])/1.96)**2)/(2*l*r))
    print('Bonferroni upper bound for four PA5 tests from marginal PSD bound',4*erfc(delta[j+1]/sig[j+1].sum()/sqrt(2)))
