from scipy.special import jn_zeros,jv
import numpy as np
j=jn_zeros(2,1)[0]
phi=j/np.pi
gap=jv(2,2*phi)-.05*j-phi*(.05*np.pi)**2/4
print(gap,1e7*1.66054e-27*1e-14/(2*6.62607015e-34))
assert gap>.20 and jv(2,2*phi)>.48
# First mask amplitude (1+exp(ix))/2 on a plane wave
N=256
x=2*np.pi*np.arange(N)/N
p=np.fft.fftfreq(N)*N
phase=2*np.pi*np.arange(48)/48
for eta in (.95*np.pi,np.pi,1.05*np.pi):
    def free(f):return np.fft.ifft(np.fft.fft(f)*np.exp(-.5j*eta*p*p))
    u=free((1+np.exp(1j*x))/2)
    H=[]
    for a in phase:
        v=free(u*np.exp(1j*phi*np.cos(x+a)))
        H.append(np.mean(abs(v)**2*np.exp(1j*x)))
    q=4*np.mean(np.exp(2j*phase)*H)
    print(eta,q.real,jv(2,phi*eta))
    assert abs(q-jv(2,2*phi*np.sin(eta/2)))<1e-10
