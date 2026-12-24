def check(value):
    if not value: raise ArithmeticError("test failed")

# Independent entropy count from bonds incident to the four unions.
for r in range(3,12):
    failures=[]
    for L in range(1,r+2):
        def region(x,y):
            if not (0<=x<3*L and 0<=y<5*L):return '-'
            if L<=x<2*L and L<=y<4*L:return 'D'
            if 2*L<=y<3*L:return 'A' if x<L else 'C'
            return 'B'
        edges=[(region(x,y),region(x+r-1,y)) for x in range(1-r,3*L) for y in range(5*L)]
        def s(R):return sum((a in R)!=(b in R) for a,b in edges)
        d=s('AB')+s('BC')-s('ABC')-s('B')
        check(d==2*sum(a=='A' and b=='C' for a,b in edges))
        if d:failures.append(L)
    check(max(failures)==r-2)
print("last failure of shifted Bell pairs checked for ranges 3 through 11")
