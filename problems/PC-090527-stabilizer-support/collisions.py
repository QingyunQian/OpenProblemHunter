"""Integer optimization for restricted syndromes. Counts unordered pairs."""
from math import comb

for n,t,r,goals in [(245,0,19,[6,81,136,172,196,211,221,227,232,235]),
                    (252,1,21,[15,88,143,179,202,218,227,234,238,241])]:
    m=n-t
    for j,goal in enumerate(goals,1):
        q=2**j-1
        for s in range(goal+1):
            z=3*m-(2 if j==1 else 3)*s
            a,b=divmod(3*m-z,q)
            assert z>a
            count=1+comb(z,2)+(q-b)*comb(a,2)+b*comb(a+1,2)
            margin=(4**t)*count-2**(r-j)
            assert (margin>0)==(s<goal)
            if s==goal-1:
                print('n',n,'dim',j,'support >=',goal,'margin',margin)
