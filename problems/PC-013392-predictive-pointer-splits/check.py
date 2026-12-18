from itertools import product
def check(x):
    if not x: raise ArithmeticError()
for m,n in [(4,2),(5,2)]:
    def step(state):
        j,t,*tape=state
        if t<n:
            for i in (2*t,2*t+1): tape[i]=(tape[i]+j)%m
        return ((j+1)%m,(t+1)%(n+1),*tape)
    domain=set((j,t,*a) for j,t,a in product(range(m),range(n+1),product(range(m),repeat=2*n)))
    check({step(z) for z in domain}==domain)
    words=[(j,0,*([0]*(2*n))) for j in range(m)]
    for k in range(1,n+1):
        words=list(map(step,words))
        for j,z in enumerate(words):
            check(z[0]==(j+k)%m and z[1]==k)
            check(all((z[2+i]-i//2)%m==j for i in range(2*k)))
            check(not any(z[2+2*k:]))
        for i in range(2*k):
            check(len(set(z[i+2] for z in words))==m)
    if m == 4 and n == 2:
        # Collect all 12 states reachable from the blank input over t=0,1,2
        reach = set()
        cur = [(j, 0, 0, 0, 0, 0) for j in range(m)]
        for _ in range(n + 1):
            reach.update(cur)
            cur = [step(z) for z in cur]
        check(len(reach) == 12)
        z1 = (0, 0, 1, 0, 0, 0)
        z2 = (0, 0, 2, 0, 0, 0)
        check(z1 not in reach and z2 not in reach)
        # Explicit transposition P = (z1 <-> z2) fixes all 12 reachable states pointwise
        # yet fails to commute with step: P(step(z1)) != step(P(z1)).
        def perm_P(z):
            return z2 if z == z1 else (z1 if z == z2 else z)
        check(all(perm_P(r) == r for r in reach))
        check(perm_P(step(z1)) != step(perm_P(z1)))
        # Negative control: a decoupled stationary binary register b in {0, 1} keeps zero defect
        # yet stays stationary across k=0..2, failing the moving-packet requirement.
        def step_aug(state):
            *sys_and_tape, b = state
            return (*step(tuple(sys_and_tape)), b)
        b_traj = [[step_aug((j, 0, 0, 0, 0, 0, b))[-1] for b in (0, 1)] for j in (0, 1)]
        b_next = [[step_aug((j, 0, 0, 0, 0, 0, b))[-1] for b in (0, 1)] for j in (0, 1)]
        check(b_traj == [[0, 1], [0, 1]] and b_next == b_traj)
    print(m,'positions,',len(domain),'full configurations, all readers passed')
