from phases import *
from tops import *
from small import small
from all_ranks import answer

SPECIAL={
    63:('00 02 11 13 22 23 33',(0,2),(F(13,2),-12,F(-149,2))),
    90:('00 01 12 14 22 33 34 44',(0,4,5),(F(533,81),F(-97,6),F(-61,2))),
    93:('00 04 11 14 22 24 33 34',(0,2,4,6),(F(13,2),-14,-4)),
    109:('00 01 12 13 22 34 35 44 55',(0,4,7,8),(F(79,12),F(-107,6),F(-27,4))),
}
def pos(poly,start):
    a,b,c=poly
    return a>=0 and 2*a*start+b>=0 and (start*a+b)*start+c>0
def diff(p,q):
    return tuple(a-b for a,b in zip(p,q))
def poly(p,m):
    return p[0]*m*m+p[1]*m+p[2]
def loss(i,t):
    if i==63:return F(3,2)*(t[0]-t[1])**2
    if i==90:return F(5,6)*(t[0]-t[1])**2+F(9,2)*t[2]**2
    if i==93:return 2*sum(a*a for a in t)
    a,b,c,d=t
    return F(5,6)*((a-b)**2+(c-d)**2)+F(3,4)*(a+b-c-d)**2
def verify():
    corelist=list(cores(4))
    assert len(set(corelist))==len(corelist)==111
    print('core counts by number of edges',sorted(Counter(map(len,corelist)).items()))
    for i,E in enumerate(corelist):
        L=lower(E)
        Q,y,h,u,S,b,g=info(E)
        p=u,-2*dot(h,L),qval(Q,b)
        assert sum(y)==1 and sum(b)==0
        for j in range(len(E)):
            if j in S:assert h[j]==g[j]==0
            else:assert y[j]==0 and b[j]==L[j] and h[j]>=0 and 16*h[j]+g[j]>=0
        if i not in SPECIAL:
            if i==102:assert pos(diff(diff(SPECIAL[90][2],(0,0,2)),p),16)
            else:assert pos(diff((F(13,2),-14,-6),p),16)
            continue
        key,A,coef=SPECIAL[i]
        assert key==' '.join(str(v)+str(w)for v,w in E) and A==tuple(S) and coef==p
        assert all(16*h[j]+g[j]>2 for j in range(len(E)) if j not in S)
        assert [y[j] for j in S]==([F(8,27),F(8,27),F(11,27)] if i==90 else [F(1,len(S))]*len(S))
        assert [b[j] for j in S]==([-2,-2,-3] if i==90 else [F(-sum(L[j]for j in range(len(E))if j not in S),len(S))]*len(S))
        for j,k in combinations(S,2):
            t=[int(a==j)-int(a==k) for a in S]
            assert loss(i,t)==2*Q[j][k]-Q[j][j]-Q[k][k]
        print('tangent and curvature',i,key)
    print('107 other cores excluded from m=16 onward')
    for m in range(16,541):
        wins,v=best(m)
        ids=[i for i,x in wins]
        true=[93] if m<=34 else ([63,93] if m==36 else [63]) if m<=37 else [109] if m==525 or m>=527 else [90]*(1+int(m%27 in (1,26)))
        assert ids==true,(m,wins)
        for i,x in wins:
            E=corelist[i]
            z=list(lower(E))
            for j,t in zip(SPECIAL[i][1],x):z[j]=t
            assert sum(z)==m and min(t-l for t,l in zip(z,lower(E)))>=0
            assert v==qval(form(E),z)
        if m in [16,34,35,36,37,38,53,55,524,525,526,527,540]:
            print('m',m,wins,'K',v/(2*m)-F(1,2))
    for i in (63,90,93):
        assert pos(diff(diff(SPECIAL[109][2],(0,0,2)),SPECIAL[i][2]),540)
    print('tail from 540 passed')
    B,c=small(4,8,16)
    for m,(v,w) in B.items():
        assert len(w)==1
        print('small m',m,'tested',c[m],'K',v/(2*m)-F(1,2),'winner',sorted(w))
    print('all rank-four tests passed')
if __name__=='__main__':verify()
