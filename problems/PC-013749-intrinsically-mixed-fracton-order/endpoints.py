"""Finite checks for the two lemmas in Section 4.5. No floating-point algebra."""
from itertools import combinations, permutations, product
from verify_all import L_haah_inf, Ltilde_haah_inf, pauli_comm_set, pauli_mul_set

def op(f,q):
    return f(q[3],q[:3])

# Every Pauli on a punctured test set. Use the full, untruncated dual
# generators that meet it, including generators centered outside the set.
for sites in [[(0,0,0,0),(1,0,0,0),(2,0,0,1),(4,0,0,0)],
              [(x,y,0,a) for x,y in ((0,0),(0,1),(1,1)) for a in (0,1)]]:
    candidates=set()
    for x,y,z,_ in sites:
        for dx,dy,dz,k in product(range(-1,2),range(-1,2),range(-1,2),range(2)):
            candidates.add((x+dx,y+dy,z+dz,k))
    dual=[op(Ltilde_haah_inf,q) for q in candidates]
    dual=[h for h in dual if (h[0]|h[1]) & set(sites)]
    count=0
    for digits in product(range(4),repeat=len(sites)):
        X={q for q,d in zip(sites,digits) if d&1}
        Z={q for q,d in zip(sites,digits) if d&2}
        P=(X,Z,0)
        if any(pauli_comm_set(P,h)<0 for h in dual): continue
        count+=1
        Q=(set(),set(),0)
        for q in Z: Q=pauli_mul_set(Q,op(L_haah_inf,q))
        if (X,Z)!=Q[:2]: raise ArithmeticError
    print("Paulis, dual generators, survivors",4**len(sites),len(dual),count)

# Also check nontrivial survivors. Take the union of two actual supports.
for q in [(0,0,0,0),(1,1,0,1)]:
    P=op(L_haah_inf,q)
    for x,y,z,a in product(range(-3,5),range(-3,5),range(-3,5),range(2)):
        if pauli_comm_set(P,op(Ltilde_haah_inf,(x,y,z,a)))!=1: raise ArithmeticError
print("two full forward supports passed")

# Purify maximally mixed X,T' by C,E. Enumerate signed permutations of CE.
# Labels (C,X,T',E). Matrices are integer, omitting a common denominator 4.
def marginal(ket,indices):
    D=1<<len(indices)
    out=[[0]*D for _ in range(D)]
    def idx(t):return sum(t[k]<<j for j,k in enumerate(indices))
    for s,t in product(ket,repeat=2):
        if all(s[k]==t[k] for k in range(4) if k not in indices):
            out[idx(s)][idx(t)]+=ket[s]*ket[t]
    return out
def pure(mat):return sum(x*x for row in mat for x in row)==16
def independent(ket,a,b):
    A=marginal(ket,a)
    B=marginal(ket,b)
    AB=marginal(ket,a+b)
    d=len(A)
    return all(4*AB[i][j]==A[i%d][j%d]*B[i//d][j//d]
               for i,j in product(range(len(AB)),repeat=2))
good=bad=0
for p in permutations(range(4)):
    for signs in product((-1,1),repeat=4):
        ket={(p[k]//2,k//2,k%2,p[k]%2):signs[k] for k in range(4)}
        ok=independent(ket,[0],[2,3]) and independent(ket,[3],[0,1])
        split=pure(marginal(ket,[0,1])) and pure(marginal(ket,[2,3]))
        if ok!=split: raise ArithmeticError
        if ok:good+=1
        else:bad+=1
if not good*bad:raise ArithmeticError
print("signed two-qubit permutations satisfying both gaps / failing",good,bad)
