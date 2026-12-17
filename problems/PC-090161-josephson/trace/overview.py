import numpy as np
from scipy.signal import find_peaks
a=np.linspace(3.001,71,68000)
C=1.085/1.5
r=np.arange(1.,72,2)[:,None]
x=np.maximum(0,(a*a-r*r)/(a*a+r*r))
F=(x**4-C*x**2).sum(0); G=(2*x*(1-x*x)*(2*x*x-C))[1:].sum(0)
if __name__=='__main__':
 print('Cinf',(32-9*np.pi)/12/(2-np.pi/2))
 for u in (F,G):
  k=find_peaks(u)[0]
  for i in k[:23]:print('%.4f: %.8f'%(a[i],u[i]),end='  ')
  print()
