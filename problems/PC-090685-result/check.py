def check(value):
    if not value: raise ArithmeticError("test failed")

groups=[[(1,0),(0,1)],[(-1,0),(-1,1)],[(0,-1),(1,-1)]]
def norm(x,y):return max(abs(x),abs(y),abs(x+y))
states=[]; ids={}; options=[]
def add(t):
    t=tuple(sorted(t))
    if t not in ids:
        ids[t]=len(states)
        states.append(t)
    return ids[t]
for g in groups:add(g)
i=0
while i<len(states):
    s=set(states[i])
    gs=[g for g in groups if not set(g)<=s]
    check(len(gs)<=2)
    opts=[]
    for order in [gs,gs[::-1]]:
        rem=s|{(0,0)}
        children=[]
        for g in order:
            alive=set(g)-rem
            rem.update(g)
            for x,y in sorted(alive):
                t={(a-x,b-y) for a,b in rem if (a,b)!=(x,y) and norm(a-x,b-y)<=3}
                check(any(set(pair)<=t for pair in groups))
                children.append(add(t))
        opts.append(children)
    options.append(opts)
    i+=1
check(len(states)==7959)
def apply(w):return [min(sum(w[j] for j in ch) for ch in opts) for opts in options]
w=[10**14]*len(states)
for k in range(80):
    a=apply(w)
    top=max(a)
    w=[max(1,t*10**14//top) for t in a]
a=apply(w)
slack=[800*x-257*y for x,y in zip(w,a)]
check(min(w)>0 and min(slack)>0)
print("states",len(states),"minimum integer slack",min(slack),"activity 257/100 passed")
