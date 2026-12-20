from batch import *
from fput import simulate
def dense(a):
    n,g,count,i,ref=a
    seed=39100+int(g*1000)*47+i+n*100000
    t,y,e=simulate(n,g,seed,count*9)
    return y,e
if __name__=='__main__':
    with Pool(10) as pool:
        for n,reps,ref in [(440,12,3),(6560,10,1)]:
            for g,count in reversed(cases):
                if g not in [.25,1.,4.,16.,64.]:continue
                f=path(n,g,ref)
                if Path(f).exists():continue
                a,b=zip(*pool.map(dense if ref==3 else one,[(n,g,count,i,ref) for i in range(reps)],chunksize=1))
                t=np.arange(1,count+1)*1.44/(1+g)**.25
                y=np.array(a)
                np.savez_compressed(f,t=t,y=y,err=b)
                print(f,t[y.mean(0)>=.9][:1],y.mean(0)[-40:].mean(),max(b),flush=True)
