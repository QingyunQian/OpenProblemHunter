"""Check winding signs for the polygonal-neighborhood contradiction."""
def winding(poly,x,y):
    result=0
    for (a,b),(c,d) in zip(poly,poly[1:]+poly[:1]):
        z=(c-a)*(y-b)-(d-b)*(x-a)
        if b<=y<d and z>0: result+=1
        if d<=y<b and z<0: result-=1
    return result

for n in range(1,31):
    e=n+1
    squares=[[(a,b),(a+1,b),(a+1,b+1),(a,b+1)]
             for a in range(-e,e) for b in range(-e,e)
             if a in (-e,e-1) or b in (-e,e-1)]
    assert sum(winding(P,0,0) for P in squares)==0
    outer=[(-e,-e),(e,-e),(e,e),(-e,e)]
    inner=[(-n,-n),(-n,n),(n,n),(n,-n)]
    assert winding(outer,0,0)==1 and winding(inner,0,0)==-1
    for k in range(2,7): assert winding(outer*k,0,0)==k
print("30 polygonal collars, cancellation and winding multiplicities passed")
