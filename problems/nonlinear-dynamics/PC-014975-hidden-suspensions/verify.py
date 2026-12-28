"""Two checks separate the abstract periodic-point count from the flowbox.
Golden-mean shift below illustrates conventions only. It is not asserted to
be a Markov partition of the selected surface map."""
from itertools import product
from fractions import Fraction as Q
primitive={}
a,b=2,1
for n in range(1,17):
    fixed=sum(all(x[i]+x[i-1]<=1 for i in range(n)) for x in product((0,1),repeat=n))
    assert fixed==b
    primitive[n]=fixed-sum(v for k,v in primitive.items() if n%k==0)
    assert primitive[n]%n==0
    a,b=b,a+b
    print(n,fixed,primitive[n]//n)
for num in range(1,501):
    x=Q(num,500)
    for c in [0,Q(1,4),Q(1,2),Q(3,4),1]:
        assert (1-c)+c*x>=min(1,x)>0
print("2500 positive-axis blend checks")
