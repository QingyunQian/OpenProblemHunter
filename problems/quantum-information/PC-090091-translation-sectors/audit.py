"""Direct detector check for the full fourfold projection and upper examples."""
import quartet as q
p=q.p
D=list(p.dual(q.x,q.z,270))
transferred=[p.word(q.lift(j,h) for j in range(270) for h in q.K if v>>j&1) for v in D]
change=len(p.basis(p.HZ+transferred))-len(p.basis(p.HZ))
assert len(D)==4 and change==0
print('fourfold projection rank',change)
W48=[14,28,37,51,80,140,182,186,200,242,258,268,314,320,328,343,380,403,422,426,
     440,463,475,479,482,498,508,521,531,535,568,585,586,641,642,744,746,817,818,
     819,820,924,966,997,998,1022,1069,1070]
W60=[0,18,37,55,62,76,78,97,101,113,115,120,122,136,157,159,173,
     180,198,217,235,242,256,258,277,281,293,295,300,302,316,337,339,353,
     360,378,397,415,422,436,438,457,461,473,475,480,482,496,517,519,533,
     544,647,648,724,827,828,904,1007,1008]
for wt,W in [(48,W48),(60,W60)]:
    w=p.word(W)
    assert w.bit_count()==wt and w.bit_length()<=1080
    s=sum((w&z).bit_count()%2 for z in p.HZ)
    r=len(p.basis(p.HX+[w]))
    assert s==0 and r==539
    per=[t for t in range(540) if all((j//540)*540+p.add(j%540,t) in W for j in W)]
    odd=[j for j in range(270) if sum(q.lift(j,h) in W for h in q.K)%2]
    assert len(p.basis(q.x+[p.word(odd)]))==len(p.basis(q.x))
    if wt==48:assert per==[0] and len(odd)==48
    if wt==60:assert 180 in per
    print("weight",wt,"syndrome",s,"rank",r,"periods",per,"odd fibers",len(odd))
