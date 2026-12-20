from batch import *
from fput import frames
def pair(a):
    g,count,i=a
    n=440;seed=39100+int(g*1000)*47+i+n*100000
    E=[]
    for j,dt,z,w in frames(n,g,seed,count*9):
        q,p=modes(z).transpose(1,0,2)
        E.append(((w*q)**2+p*p)/2)
    E=np.concatenate(E)
    def subsample(s):
        b=E[::s]
        u=np.cumsum(b,axis=0)-.5*b
        ix=np.arange(1,count+1)*(3//s)
        return ind(u[3*ix]-u[2*ix])
    return subsample(3)
if __name__=='__main__':
    with Pool(8) as pool:
        for g,count in cases:
            if g in [.25,1.,4.,16.,64.]:
                y=pool.map(pair,[(g,count,i)for i in range(12)])
                np.save('series/paired%g.npy'%g,np.array(y))
                print('paired',g,flush=True)
