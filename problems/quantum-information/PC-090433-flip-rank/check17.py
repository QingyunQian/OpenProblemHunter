"""Length 17, with a local example of the profile deliberately left out."""
from collections import Counter
from itertools import combinations, combinations_with_replacement


def dot(a,b):
    return (a & b).bit_count() % 2


def rank_two():
    ws = [w for w in combinations_with_replacement([8,12,14,16],3) if sum(w)==34]
    assert ws == [(8,12,14)]
    assert sorted(17-w for w in ws[0]) == [3,5,9]
    print('rank two weights and multiplicities',ws[0],(3,5,9))


def larger_ranks():
    for r in (3,4,5):
        budget = 8+2**(r-1)
        valid=[]
        for n in range(r,budget//4+1):
            for delta in combinations_with_replacement([4,6,8],n):
                if sum(delta)==budget and (n!=r or all(2*d%(2**(r-1))==0 for d in delta)):
                    valid.append(delta)
        assert valid==[(4,)*{3:3,4:4,5:6}[r]]
        m=len(valid[0])
        labels=[x for x in range(1,1<<m) if r!=5 or x.bit_count()%2==0]
        multiplicities=[x.bit_count()*8//(1<<(r-1))-1 for x in labels]
        assert len(labels)==(1<<r)-1 and sum(multiplicities)==17
        columns=[x for x,n in zip(labels,multiplicities) for _ in range(n)]
        print('rank',r,'excesses',valid[0],'multiplicities',dict(Counter(multiplicities)))
        if r==3:
            assert sorted(multiplicities)==[1,1,1,3,3,3,5]
            continue
        triples=sorted({tuple(i for i,x in enumerate(columns) if dot(s,x))
                        for s in range(1<<m) if s.bit_count()==3})
        assert all(len(t)==8 for t in triples)
        assert all(len(set(t)&set(u))==4 for t,u in combinations(triples,2))
        signatures=[tuple(i in t for t in triples) for i in range(17)]
        assert all((signatures[i]==signatures[j])==(columns[i]==columns[j])
                   for i,j in combinations(range(17),2))
        common=set.intersection(*(set(t) for t in triples))
        assert len(common)==(3 if r==4 else 2)
        print('distinct triple-sum tests',len(triples),'common points',len(common))


def local_example():
    # First five coordinates are affine parameters. The sixth bit is always one.
    data={}
    for i,p in enumerate([0,1,2]):
        data[32+p]=1<<i
        for y in (8,16,24):
            data[32+p+y]=7^(1<<i)
    for x in range(3,8):
        data[32+x]=7
    assert len(data)==17
    assert sorted(Counter(data.values()).values())==[1,1,1,3,3,3,5]
    for i in range(6):
        for j in range(6):
            acc=0
            for x,label in data.items():
                if x>>i&1 and x>>j&1:
                    acc ^= label
            assert acc==0
    cuts=Counter()
    for s in range(1,64):
        cut=[label for x,label in data.items() if dot(s,x)]
        if cut and len(cut)<=8:
            cuts[tuple(sorted(Counter(cut).values()))]+=1
    assert (1,)*7 in cuts and (1,3,3) in cuts
    print('exceptional local example, nonempty affine cuts of size at most eight')
    for shape,n in sorted(cuts.items()):
        print(shape,n)


if __name__=='__main__':
    rank_two()
    larger_ranks()
    local_example()
    print('PASS')
