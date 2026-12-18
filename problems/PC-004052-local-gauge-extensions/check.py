from itertools import product
# Finite analogue of densities constant on two-point cells versus point labels.
for p in (2,3,5):
    labels=list(product(range(p),repeat=4))
    apart=[g for g in labels if g[0]==0]
    def fixed(h,group):return all(sum(a*b for a,b in zip(g,h))%p==0 for g in group)
    for point in (False,True):
        H=[h for h in labels if point or (h[0]==h[1] and h[2]==h[3])]
        inv=[h for h in H if fixed(h,labels)]
        sub=[h for h in H if fixed(h,apart)]
        if inv!=[(0,0,0,0)]:raise ArithmeticError
        if len(sub)!=(p if point else 1):raise ArithmeticError
        if point and {sum(h)%p for h in sub}!=set(range(p)):raise ArithmeticError
        print("modulus",p,"point labels",point,"all-fixed",len(inv),"off-point-fixed",len(sub))
print("finite coefficient tests passed")
