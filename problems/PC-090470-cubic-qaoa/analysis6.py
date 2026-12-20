from tensor import *
from enumerate_cones import enumerate_all
from collections import Counter
def counts(s):
    a=b=l=0
    for i in s:
        if GROUPS[i][0]==0:a+=1
        else:
            for j,k in pp[i]:
                if j//4==k//4:b+=1
                else:l+=1
    return a,b,l
def analyze(factory=default):
    g,b=factory()
    f,d=maker(g,b)
    t=f(())
    print(g,b,"tree",t/d,flush=True)
    bins={}
    bad=[]
    n=0
    for s in enumerate_all():
        n+=1
        diff=f(s)-t
        i,j,l=counts(s)
        key=(i,j,l)
        if key not in bins or bins[key][0]>diff:bins[key]=diff,s
        if n%5000==0:print("processed",n,flush=True)
    print("orbits",n,len(bins))
    lo,hi=-1,1
    for (i,j,l),(y,s) in sorted(bins.items()):
        v=(56*y+t*l)/(56*d)
        if i==j and v<0:bad.append((v,(i,j,l),s))
        if i>j and v/(i-j)<hi:hi=v/(i-j);h=(i,j,l,s)
        if i<j and v/(i-j)>lo:lo=v/(i-j);r=(i,j,l,s)
        if (i+j+l)<=2:print(i,j,l,s,y/d)
    print("limits",lo,r,hi,h,"bad",len(bad),sorted(bad)[:3])
    print("min",sorted([(v/d,k,s)for k,(v,s) in bins.items() if k[2]==0])[:5])
if __name__=='__main__':analyze()
