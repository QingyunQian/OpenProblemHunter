from kernel import *
from all_ranks import answer
from phases import best
for r,n in [(2,15),(3,10),(3,100000000001),(4,5),(4,33),(4,523),(4,10**30+17)]:
    m=n+r-1
    v,w=answer(n,r)
    if r==3:assert v==F(55*m*m-99*m-27-10*int((n-1)%3!=0),18*m)
    if r==4 and m==8:assert v==F(14089,960)
    if r==4 and m>=16:
        a,b=best(m)
        assert b/(2*m)-F(1,2)==v and len(a)==len(w)
    print(r,n,v,len(w),flush=True)
