import itertools
N=279
A=[0,4*9+2,18*9+5,30*9+1]
B=[0,3*9+4,19*9,23*9+6]
def add(x,y):
 return ((x//9+y//9)%31)*9+((x+y)%9)
def shift(G,x):
 return sum(1<<add(x,y)for y in G)
def reduce(tab,x,a=0):
 while x:
    p=x.bit_length()
    if p not in tab:break
    row,b=tab[p]
    x^=row;a^=b
 return x,a
def insert(tab,x,a=0):
 x,a=reduce(tab,x,a)
 if x:tab[x.bit_length()]=x,a
 return x,a
def cases(side):
 C,D=(A,B)if side==0 else(B,A)
 piv={};stab={};kernel=[];lifts=[]
 for x in range(N):
    insert(stab,shift(C,x)^(shift(D,x)<<N))
    y,v=insert(piv,shift(C,x),1<<x)
    if not y:kernel.append(v)
 assert len(piv)==len(stab)==273 and len(kernel)==6
 # Add logical cosets to the spanning list and assign 12 coordinates.
 count=0
 def label(w):
    nonlocal count
    r,k=reduce(stab,w)
    if r:
        insert(stab,w,1<<count);k=1<<count;count+=1
    return k
 for x in range(N):
    y,v=reduce(piv,shift(D,x))
    assert not y
    lifts.append((v,label((1<<x)^(v<<N))))
 ker=[]
 for i in range(64):
    v=0
    for j,z in enumerate(kernel):
        if i>>j&1:v^=z
    ker.append((v,label(v<<N)))
 assert count==12
 assert len({v for v,l in ker})==64
 assert all(all(((v>>(9*i))&511) in (0,511) for i in range(31))for v,l in ker)
 return lifts,ker
if __name__=='__main__':
 for side in (0,1):
    lifts,ker=cases(side)
    with open('side%d'%side,'w') as f:
        for v,l in [lifts[(i%31)*9+i%9] for i in range(279)]+ker:
            print(*[(v>>64*j)&((1<<64)-1) for j in range(5)],l,file=f)
 print('Ranks verified, 12 logical coordinates per side')
