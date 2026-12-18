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
    print(m,'positions,',len(domain),'full configurations, all readers passed')
