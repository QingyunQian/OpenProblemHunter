from fractions import Fraction as F
def count(path):
    # winding about (0,0) via crossing the positive x ray
    ans=0
    for (x,y),(u,v) in zip(path,path[1:]):
        assert y and v
        if y*v<0:
            a=F(x*v-u*y,v-y)
            assert a
            if a>0:ans+=1 if y<0 else -1
    decrease=sum(max(y-v,0) for (_,y),(_,v) in zip(path,path[1:]))
    return ans,decrease
a=[(-1,-1),(1,-1),(1,1),(-1,1),(-1,-1)]
for k in [1,2,3,7]:
    q=a[:-1]*k+a[:1]
    assert count(q)==(k,2*k)
    assert count(q[::-1])==(-k,2*k)
    print('closed',count(q),'reversed',count(q[::-1]))
print('three monotone sides, decrement on closure',count(a[:-1]),count(a))
assert count(a[:-1])[1]==0 and count(a)[1]==2
