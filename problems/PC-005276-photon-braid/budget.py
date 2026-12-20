# Independent conservative bounds in projected pair-energy units.
from verify import *
w0=w[x==0][0]*m[x==0][0]
Emax=max((2*d+1)/((d+1)*w0),1/((d+1)*w[x==1][0]))
b=1-Emax/delta
a=1+Emax/delta
maxK=(2*d+1)/((d+1)**2*w.min())
c=min((1-2/delta)/2,b/(1+4/delta))*b**(2*N-2)
gap=c*.26/(1+2*15*maxK/delta)/a**(2*N)
print('Emax, band condition, onsite max, gap lower',Emax,a/b,maxK,gap)
Ed=d*(d+1)/((d+1)*w0)
sigma=(a**N*1.30+N*Ed/delta*a**(N-1))/b**N
print('pin derivative, transported rms upper',Ed,sigma)
Gnorm=N*1.5*d
omega=gap/5000
T=2*np.pi/omega
print('stationary reference',omega,T,'perturbed gap',gap-2*omega*Gnorm)
eigen_error=2*np.pi*omega*sigma**2/(gap-2*omega*Gnorm)
weight=(omega*sigma/(gap-2*omega*Gnorm))**2
print('phase error per arm',eigen_error,'spectral leakage weight',weight)
print('rate limits for loss 95% and additional coherence 98%',-np.log(.95)/(N*T),-np.log(.98)/T)
print('illustration U/(2pi)=1MHz, seconds',T/2/np.pi/1e6)
# Direct adiabatic theorem using the exact rotating ground vector.
HP=N*Ed/b**2
v=(2*sigma+2*np.pi*2*Gnorm*sigma)/gap +2*np.pi*3*HP*sigma/gap**2
print('unassisted omega for error 0.01',.01/v,'period',2*np.pi*v/.01)
print('fast rotating measurement period and loss/coherence limits',2000.,-np.log(.95)/12000,-np.log(.98)/2000)
