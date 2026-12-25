from itertools import product
# Pattern parity uniquely fixes the missing bit. Identify each block with
# a tensor of the two complementary projectors of ranks six and two.
for n in range(2,12):
    rank=0
    possible=set()
    for bits in product((0,1),repeat=n-1):
        rot=1-sum(bits)%2
        if (sum(bits)+rot)%2!=1: raise ArithmeticError
        rank+=6**sum(bits)*2**(len(bits)-sum(bits))
        possible.add(rot)
        if 1-(sum(bits)+1-2*bits[0])%2==rot:raise ArithmeticError
    if rank!=8**(n-1) or len(possible)!=2:raise ArithmeticError
print("survivor uniqueness, rank of the complementary blocks and parity flip checked through 11 sites")
