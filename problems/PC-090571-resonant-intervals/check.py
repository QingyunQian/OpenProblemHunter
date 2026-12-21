"""Integer combinatorial checks for disjoint controls and resonances."""
from itertools import product


def runs(colors):
    i = 0
    while i < len(colors):
        last = max(j for j in range(i,len(colors)) if colors[j] == colors[i])
        if last != i:
            yield i,last
        i = last+2 if last!=i else last+1


count = 0
for m,n in [(2,14),(3,9),(4,7)]:
    for word in product(range(m),repeat=n):
        end = -1
        sites = 0
        for a,b in runs(word):
            assert a>end and word[a]==word[b]
            sites += b-a
            end = b+1
        assert sites>=n+1-2*m
        count+=1
print('Verified packing on',count,'words')
for length in range(1,12):
    same = flipped = 0
    for row in product([-1,1],repeat=length+2):
        change = row[0]*row[1]+row[-2]*row[-1]==0
        new = row[:1]+tuple(-v if change else v for v in row[1:-1])+row[-1:]
        J = [19]+list(range(1,length))+[19]
        energy = lambda s:sum(w*x*y for w,x,y in zip(J,s,s[1:]))
        assert energy(row)==energy(new)
        same+=not change
        flipped+=change
    assert same==flipped
print('Verified equal boundary energy and zero signed correlation through 11 interior sites')
