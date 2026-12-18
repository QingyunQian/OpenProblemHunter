from itertools import product
H=16
P=[(h,d) for h in range(1,H) for d in range(h+1,H)]
def mass(h,d): return h*h+d+3
def drive(pair,x,A):
    h,d=pair
    J=(h+d)/8
    up=(h-J,h)
    dn=(-d,-d+J)
    s=[x,x]
    for g in (A,-A,0):
        for i in (0,1,0,1):
            v=g+J*s[1-i]
            if s[i]<0 and v>=up[i]: s[i]=1
            elif s[i]>0 and v<=dn[i]: s[i]=-1
    if s[0]!=s[1]: raise ArithmeticError("split pair")
    return s[0]
def train(W):
    S=[-1]*len(P)
    for A in W: S=[drive(p,x,A) for p,x in zip(P,S)]
    return S
def D(W,B):
    S=train(W)
    return sum(mass(*p) for p,x in zip(P,S) if drive(p,x,B)!=x)
V=[i+.5 for i in range(H)]
T={(A,B):D([A],B) for A in V for B in V}
for h,d in P:
    r=sum(i*j*T[d+i*.5,h+j*.5] for i,j in product([-1,1],repeat=2))
    if r!=mass(h,d): raise ArithmeticError((h,d,r))
W=[13.5,8.5,4.5]
S=train(W)
if S!=train(W*10): raise ArithmeticError("drift")
for (h,d),s in zip(P,S):
    if (s>0)!=(min([a for a in W if h<a]+[H])<d): raise ArithmeticError("staircase")
print("recovered",len(P),"bins")
for W in ([8.5],W,W[::-1]):
    print(W,[D(W,b) for b in V])
# All cross-pair fields below 0.1 for every site.
# Enumerate actual finite-network quasistatic switches using a fine ramp.
Q=[(2,6),(4,7),(1,3),(3,5)]
def network(order):
    state=[-1]*8
    for A in [6.5,4.5,2.5]*3+[3.5]:
        for j in list(range(int(20*A)+1))+list(range(int(20*A),-int(20*A)-1,-1))+list(range(-int(20*A),1)):
            for _ in range(10):
                old=state[:]
                for i in order:
                    h,d=Q[i//2]
                    J=(h+d)/8
                    y=j/20+J*state[i^1]+sum(.012*(-1)**(i*k)*state[k] for k in range(8) if k//2!=i//2)
                    if state[i]<0 and y>=h-J+J*(i%2): state[i]=1
                    elif state[i]>0 and y<=-d+J*(i%2): state[i]=-1
                if old==state: break
            else: raise ArithmeticError("cascade")
        yield state[:]
for order in (range(8),range(7,-1,-1)):
    x=[-1]*4
    for y,A in zip(network(order),[6.5,4.5,2.5]*3+[3.5]):
        x=[drive(p,u,A) for p,u in zip(Q,x)]
        if y!=[u for u in x for _ in (0,1)]: raise ArithmeticError(y)
    print("coupled network",x)
