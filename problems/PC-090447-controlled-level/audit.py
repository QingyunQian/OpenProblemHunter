"""Full register-level check at r=2,3. Use the literal two commutator words."""
from verify import Machine
from random import Random

def invert(word):
    return [(b,a,-power) for b,a,power in reversed(word)]

def difference(word,bit):
    return [(b^(bit==0),a^(bit==1),p) for b,a,p in invert(word)] + word

def run(r,k):
    T=Machine(r)
    h=4 if k==4 else 8
    t=h.bit_length()-1
    e=r+T.M.bit_length()-1
    zero=(0,0,0)
    empty=zero if k==4 else (zero,zero)

    def circuit(state,a,direction):
        ans=[None]*h
        for j in range(h):
            l=(j+1)%h
            src,dst=(j,l) if direction==1 else (l,j)
            # A bank action is involutive. To undo, first reverse the move.
            w=state[src]
            if k==4:
                ans[dst]=(T.A(w) if j in [0,3] else T.B(w)) if a else w
            else:
                x,y=w
                if j in [1,3,4,6]:
                    ans[dst]=(T.A(x),T.B(y))
                else:
                    ans[dst]=(y,x) if a else w
        return ans

    w=[(0,0,1)]
    for bit in [0]*t+[1]*e:
        w=difference(w,bit)
    for b in (0,1):
        for a in (0,1):
            data=[empty]*h
            data[h//2]=T.init if k==4 else (T.init,zero)
            phase=0
            # Offsets track the net X gates to the right of each occurrence.
            for x,z,direction in w:
                if b^x:
                    data=circuit(data,a^z,direction)
                    phase+=direction
            assert phase==0
            expected=[empty]*h
            point=(T.init[0],1+(1<<r),0)
            expected[h//2]=point if k==4 else (point,zero)
            assert data==expected
    print('r',r,'k',k,'word size',len(w),'all four branches flip the high counter bit')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for r in (2,3):
        for k in (4,3):
            run(r,k)
