import numpy as np
from scipy.stats import qmc
# in eV, angstrom
t=np.array([.06,.012,.010]);a=6.;W=4*t.sum();mu=-.028
D=4*np.pi*14.3996/a
U=.04
def occ(x):
    return 1/(1+np.exp((x-mu)/.003))
def band(k):
    v=-2*(np.cos(k)*t).sum(axis=1)
    j=2*t[0]*np.sin(k[:,0])
    return v,j
def sample(i,bits):
    points=qmc.Sobol(9,scramble=True,seed=i+17).random_base2(bits)*2*np.pi
    k,l,q=np.split(points,3,axis=1)
    x,j=band(k)
    y,g=band(l)
    z,b=band(k+q)
    w,c=band(l-q)
    f=occ(x)
    win=f*occ(y)*(1-occ(z))*(1-occ(w))
    E=z+w-x-y
    A=(j+g-b-c)**2*win
    wp2=D*2*(2*t[0]*np.cos(k[:,0])*f).mean()
    return np.array([2*f.mean(),wp2]+[np.pi*D*U**2*np.mean(A*(abs(E-om)<hw))/2/hw/om**4 for hw in [.02,.01] for om in [.4,.46,.52,.58]])
def average(n,bits):
    data=np.array([sample(i,bits) for i in range(n)])
    print('bandwidth, doubles',W,2*W)
    print('fill, Drude energy squared, and absorption histograms')
    print(data.mean(0))
    print('replicate SE',data.std(0,ddof=1)/np.sqrt(n))
    print("bare real",3-data[:,1].mean()/np.array([.4,.46,.52,.58])**2)
average(24,19)
from scipy.stats import poisson
# optical phonon sideband envelope and disorder broadened bandwidth
def tails(hbarw,S,dis,temperature):
    for om in (.46,.52,.58):
        j=int(np.ceil((om-.01-W-2*dis)/hbarw))
        mu=S/(1-np.exp(-hbarw/temperature))
        tail=poisson.sf(j-1,mu)
        # upper bound on the real part of intraband conductivity-weight area
        # as an equivalent average imaginary dielectric constant
        print("threshold, phonons, tail, bin bound",om,j,tail,tail*np.pi*(4*t[0]*D)/(2*.02*(om-.01)))
tails(.020,.2,.003,.003)
tails(.030,.4,.003,.026)
# independent-particle susceptibility proxy at temperature .003 for diagonal nesting and uniform
u=np.linspace(-np.pi,np.pi,80,endpoint=False)
k=np.stack(np.meshgrid(u,u,u),axis=-1).reshape(-1,3)
x=band(k)[0]
print("uniform U*chi",U*np.mean(occ(x)*(1-occ(x)))/.003)
for q in [np.array([z,np.pi,np.pi]) for z in (2.5,2.65,2.8,np.pi)]:
    y=band(k+q)[0]
    diff=y-x
    d=np.divide(occ(x)-occ(y),diff,out=occ(x)*(1-occ(x))/.003,where=abs(diff)>1.e-10)
    print("test q, U*chi",q,U*d.mean())
