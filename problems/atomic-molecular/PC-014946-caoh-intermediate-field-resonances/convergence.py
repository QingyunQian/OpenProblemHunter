"""Certified comparisons on printed rates. Units are 1e-11 cubic centimetres per second."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import csv
Lvals=range(4,17,2)
fields=(35,65,600)
fig={int(Q(f)):Q(y)*10**11 for f,y,_,_ in list(csv.reader(open('overlay.csv')))[1:] if y!='nan' and Q(f) in fields}
m=[-2]*2+[-1]*6+[0]*8+[1]*6+[2]*2
pair=[x+y for x,y in combinations_with_replacement(m,2)]
def rows(fn,refined=False):
    from math import exp
    rm,step=(10000,.02) if refined else (4000,.05)
    pos=30.
    nstep=0
    while pos<rm-1e-9:
        pos=min(rm,pos*exp(step),pos+150)
        nstep+=1
    ans={}
    for line in Path(fn).read_text().splitlines():
        t=line.split()
        L,E,M,n,steps,count=map(int,t[:6])
        assert (L,E,M) not in ans and steps==nstep
        assert count==(L-M)//2+1 and len(t)==10+L//2
        expected=sum(abs(M-a)<=l for l in range(0,L+1,2) for a in pair)
        if not M:
            expected=(expected+12*(1+L//2))//2
        assert n==expected
        qu,inel,sr,*ls=(Q(v)*10**11 for v in t[6:])
        assert abs(qu-sum(ls))<Q('1e-10') and abs(qu-inel-sr)<Q('1e-10')
        assert qu>0 and inel>0 and sr>=-Q('1e-9')
        assert all((l>=M or x==0) and x>=-Q('1e-9') for l,x in zip(range(0,L+1,2),ls))
        ans[L,E,M]=qu,inel,sr,ls
    return ans
def fmt(v):return ' '.join('%.8f'%float(z) for z in v)
def vectors(r,L,E):
    return {(l,M):q*(1+(M>0)) for M in range(L+1) for l,q in zip(range(0,L+1,2),r[L,E,M][3]) if l>=M}
def run():
    r=rows('scan.txt')
    assert set(r)=={(L,F,M) for L in Lvals for F in fields for M in range(L+1)}
    for line in Path('blocks.txt').read_text().splitlines():
        if not line or not line[0].isdigit():continue
        f,m0,_,v,*_=line.split()
        assert abs(r[4,int(Q(f)),int(m0)][0]/(Q(v)*10**11)-1)<Q('1e-7')
    print(len(r),'blocks, exact decimal checks and L=4 cross-check passed')
    print('L F entrances K inelastic absorption new_L signed_change_old absolute_change_old change_total')
    K={}; delta={}; D={}
    for L in Lvals:
        for E in fields:
            v=vectors(r,L,E)
            count=sum(1+(M>0) for l,M in v)
            assert count==(L+1)*(L+2)//2
            K[L,E]=sum(v.values())
            q,i,s=(sum(r[L,E,M][j]*(1+(M>0)) for M in range(L+1)) for j in range(3))
            assert abs(K[L,E]-q)<Q('1e-9')
            if L==4:
                print(L,E,count,fmt([K[L,E],i,s]),'- - - -')
                continue
            old=vectors(r,L-2,E)
            incoming=sum(q for (l,M),q in v.items() if l==L)
            drift=sum(v[j]-a for j,a in old.items())
            spread=sum(abs(v[j]-a) for j,a in old.items())
            delta[L,E]=K[L,E]-K[L-2,E]
            D[L,E]=spread+sum(abs(q) for (l,M),q in v.items() if l==L)
            assert incoming+drift==delta[L,E] and abs(delta[L,E])<=D[L,E]
            print(L,E,count,fmt([K[L,E],i,s,incoming,drift,spread,delta[L,E]]))
        assert K[L,35]>K[L,65]
    print('Remaining movement through L=16. Start L, field, max absolute net change, variation bound, channelwise variation bound')
    for l in (4,8,10,12,14):
        for E in fields:
            later=range(l+2,17,2)
            mx=max(abs(K[L,E]-K[l,E]) for L in later)
            tv=sum(abs(delta[L,E]) for L in later)
            l1=sum(D[L,E] for L in later)
            assert mx<=tv<=l1
            print(l,E,fmt([mx,tv,l1]))
    print('L=16 diagnostics. Field, figure, ratio, M=0 alone, sum for incoming L<=4, relative last step, conditional tail for q=.9, critical q for 20% digitization')
    for E in fields:
        a=K[16,E]
        low=sum(x for (l,M),x in vectors(r,16,E).items() if l<=4)
        gap=max(a-Q('1.2')*fig[E],Q('.8')*fig[E]-a,0)
        last=abs(delta[16,E])
        print(E,fmt([fig[E],a/fig[E],r[16,E,0][0],low,last/a,9*last,gap/(gap+last) if gap+last else 0]))
    print('K35/K65 and relative margin to inversion',fmt([K[16,35]/K[16,65],(K[16,35]-K[16,65])/(K[16,35]+K[16,65])]))
    gap=K[16,35]-K[16,65]
    need=abs(delta[16,35])+abs(delta[16,65])
    print('critical common contraction for ordering',fmt([gap/(gap+need)]))
    assert gap>9*need
    print('Smallest 35/65 individual entrance ratio and location at each cutoff')
    for L in Lvals:
        v,w=(vectors(r,L,E) for E in fields[:2])
        ratio,j=min((v[j]/w[j],j) for j in v if w[j]>0)
        print(L,j,float(ratio))
    a=vectors(r,16,35)
    b=vectors(r,16,65)
    core=[j for j in a if j[0]<=4]
    print('L=16 min 35/65 on original entrances',float(min(a[j]/b[j] for j in core)))
    print('Required fractional loss of K35 low-wave subtotal to reach 120% of figure',fmt([1-Q('1.2')*fig[35]/sum(a[j] for j in core)]))
    match=rows('match.txt',True)
    assert set(match)=={(16,E,0) for E in fields}
    print('Independent radial test for M=0 at L=16. F coarse fine relative change')
    for E in fields:
        x,z=r[16,E,0][0],match[16,E,0][0]
        print(E,fmt([x,z,z/x-1]))
    print('PASS finite angular comparison. Infinite-tail extrapolations are conditional.')
if __name__=='__main__':run()
