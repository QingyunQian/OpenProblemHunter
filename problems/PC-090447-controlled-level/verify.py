"""Deterministic finite checks of the counter, bank words and orbit. Python 3.10+."""
from random import Random
from collections import deque

def program(r):
    # Bit 0 is the enable, bits 1..r hold the value (LSB at 1).
    # Carry c[i] has index r+i-1 for i>=2, c[1] aliases bit 1.
    def carry(i):
        return 1 if i == 1 else r+i-1
    def make(i):
        return carry(i-1), i, carry(i)
    gates = [make(i) for i in range(2,r)]
    for i in range(r-1,0,-1):
        gates.append((0,carry(i),i+1))
        if i>1:
            gates.append(make(i))
    gates.append((0,0,1))
    return gates

def singleton(t,M):
    # Expressions for delta_t in the two reflected clock spaces, by paths
    # from the two fixed points 0 and -1. Use 2M-bit integer coefficients.
    labels = {0:1, M-1:1<<M}
    queue = deque(labels)
    while queue:
        a = queue.popleft()
        for h in [0,1]:
            b = (-2*h-a)%M
            if b not in labels:
                labels[b] = labels[a] ^ (1<<(h*M+(a+h)%M)) ^ (1<<(h*M+(b+h)%M))
                queue.append(b)
    assert len(labels)==M
    return labels[t]

class Machine:
    def __init__(self,r):
        self.gates=program(r)
        self.g=len(self.gates)
        self.M=M=1<<(2*self.g-1).bit_length()
        self.width=2*M+2*r-1+2*self.g
        self.init=(1 | (1<<(M+1)),1,0)
        self.mask=[singleton(2*i,M)^singleton(2*i+1,M) for i in range(self.g)]
        assert self.g==3*r-4 and self.width<32*r
        for i,m in enumerate(self.mask):
            assert self.reflect(m,0)==m
            for t in range(M):
                c=(1<<t)|(1<<(M+(t+1)%M))
                assert ((m&c).bit_count()&1) == (t in (2*i,2*i+1))
        # An acyclic order for the nonlinear wires.
        order=[0,1]
        for i in range(1,r):
            if i>1: order.append(r+i-1)
            order.append(i+1)
        for u,v,w in self.gates:
            assert max(order.index(u),order.index(v))<order.index(w)

    def reflect(self,c,a):
        out=0
        while c:
            low=c&-c
            h,i=divmod(low.bit_length()-1,self.M)
            out |= 1 << (h*self.M+(a-i)%self.M)
            c ^= low
        return out

    def B(self,state):
        c,y,x=state
        for i,(u,v,_) in enumerate(self.gates):
            if (self.mask[i]&c).bit_count()&1:
                x ^= (((y>>u)&1)+2*((y>>v)&1))<<(2*i)
        return self.reflect(c,0),y,x

    def A(self,state):
        c,y,x=state
        for i,(_,_,w) in enumerate(self.gates):
            if (x>>(2*i))&3 == 3:
                y ^= 1<<w
        return self.reflect(c,1),y,x

    def P(self,state):
        return self.A(self.B(state))

    def bank(self,kind,selector,j,state):
        if kind==4:
            if j in (0,3):
                return self.A(state) if selector else state
            return self.B(state) if selector else state
        x,y=state
        if j in (0,2,5,7):
            return (y,x) if selector else (x,y)
        return self.A(x),self.B(y)

    def walk(self,kind,selector,start,state,count):
        h=4 if kind==4 else 8
        for i in range(count):
            state=self.bank(kind,selector,(start+i)%h,state)
        return state

def verify(r):
    T=Machine(r)
    e=r+T.M.bit_length()-1
    rnd=Random(90447+r)
    def rand():
        return rnd.getrandbits(2*T.M), rnd.getrandbits(2*r-1), rnd.getrandbits(2*T.g)
    for _ in range(12):
        w=rand()
        assert T.A(T.A(w))==w and T.B(T.B(w))==w
        for kind,h in [(4,4),(3,8)]:
            state=w if kind==4 else (w,rand())
            for a in [0,1]:
                for j in range(h):
                    assert T.walk(kind,a,j,state,h)==state
                z=T.walk(kind,a,0,state,h//2)
                if not a:
                    assert z==state
                elif kind==4:
                    assert T.P(z)==state
                else:
                    assert z[0]==T.P(state[0]) and T.P(z[1])==state[1]
    if r<=9:
        s=T.init
        for tick in range(1,2**e+1):
            s=T.P(s)
            if tick%T.M==0:
                assert s==(T.init[0],1+2*((tick//T.M)%(1<<r)),0)
            assert (s==T.init)==(tick==2**e)
        mode='full orbit'
    else:
        for val in (0,1,2**r-2,2**r-1,rnd.getrandbits(r)):
            s=(T.init[0],1+2*val,0)
            for tick in range(T.M):
                s=T.P(s)
            assert s==(T.init[0],1+2*((val+1)%(1<<r)),0)
        mode='five increments'
    print(r,T.g,T.M,T.width,e,4*T.width+1,e+4,16*T.width+1,e+5,mode)

if __name__=='__main__':
    if not __debug__: raise SystemExit('use standard assertion mode')
    print('r gates M w e n4 lower4 n3 lower3 test')
    for r in [2,3,4,5,6,7,8,9,12,20,32]:
        verify(r)
