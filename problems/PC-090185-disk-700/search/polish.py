from hop import relax
import numpy as np
x = np.loadtxt('set2-1.txt')
for k in range(4):
    x,e,g,c=relax(x,217,3000)
    print(k,e,g,c)
np.savetxt('polished.txt',x,fmt='%.17g')
