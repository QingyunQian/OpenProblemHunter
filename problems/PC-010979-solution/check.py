# SPDX-License-Identifier: Apache-2.0
"""Sparse state test including physical registers. Standard library only."""
from itertools import product
from math import prod

def check(ok):
    if not ok:
        raise ArithmeticError("port check failed")

# Doubled space coordinates. A port carries the signal label (t,x)
# and the *named* clock and position pairs (a,u), (b,v), (l,w).
mod=(23,19,23,19,23,19,23,19)
def norm(p):
    return tuple(i % n for i,n in zip(p,mod))
def move(p,old,new):
    return norm(i-j+k for i,j,k in zip(p,old,new))

pi=({4:10,6:12,8:4,10:6,12:8},{4:8,6:10,8:12,10:4,12:6})
def change(c,p,inv=False):
    t,x,a,u,b,v,l,w=p
    d=(2-4*c)*(-1 if inv else 1) if t in pi[c] else 0
    return norm((pi[c ^ int(inv)].get(t,t),x-d,a,u-d,b,v-d,l,w-d))

# Check every value in each independent factor for each time and control.
for c in (0,1):
    check(len({pi[c].get(t,t) for t in range(23)})==23)
    for t in range(23):
        for i in range(1,8):
            images=set()
            for z in range(mod[i]):
                p=[t]+[0]*7
                p[i]=z
                q=change(c,p)
                images.add(q[i])
                check(change(c,q,True)==tuple(p))
                if t not in pi[c]:check(q==tuple(p))
            check(len(images)==mod[i])
print("inverse on every time/coordinate factor, exterior ports fixed")

# Two independently specified tables, each with its own time and origin.
# Rows give signal t,x, A and B physical clocks and stations, C clock, station.
def dock(t):
    return (t,0,t,0,t,0,t,0)
A=(
 ((8,0,8,0,4,2,8,0),(10,1,10,0,6,2,10,0),(12,2,12,0,8,2,12,0)),
 ((4,-2,4,0,8,-2,4,0),(6,-1,6,0,10,-2,6,0),(8,0,8,0,12,-2,8,0)))
B=(
 ((4,-2,8,-2,4,0,8,-2),(6,-1,10,-2,6,0,10,-2),(8,0,12,-2,8,0,12,-2)),
 ((8,0,4,2,8,0,4,2),(10,1,6,2,10,0,6,2),(12,2,8,2,12,0,8,2)))
def path(table,c):
    return [dock(3)]+[norm(p) for p in table[c]]+[dock(13)]
for c in (0,1):
    aa,bb=path(A,c),path(B,c)
    check(list(map(lambda p:change(c,p),aa))==bb)
    check(aa!=bb)
    for u,v in zip(aa,aa[1:]):check(u[0]<v[0])
    for u,v in zip(bb,bb[1:]):check(u[0]<v[0])
print("matched all ports, distinct intermediate histories")

# Key = six matter bits (wires first, then memories), coherent offset, port.
# Amplitudes with the same key must interfere, especially after the C inverse.
def close(a,b):
    return all(abs(a.get(k,0)-b.get(k,0))<1e-11 for k in a.keys()|b.keys())
def act(v,fn):
    out={}
    for (m,s,p),amp in v.items():
        for n,q,z in fn(m,s,p):
            k=(n,s,q)
            out[k]=out.get(k,0)+z*amp
    return {k:z for k,z in out.items() if abs(z)>1e-14}
def wire(v,fn):
    return act(v,lambda m,s,p:[(m,fn(m[2],s,p),1)])
def chart(v):
    return wire(v,lambda c,s,p:change(c,p))
def local(m,p,j,U):
    for a,b in product(range(2),repeat=2):
        n=list(m)
        n[j],n[j+3]=a,b
        yield tuple(n),p,U[2*a+b][2*m[j]+m[j+3]]
def flip(m,p,j,bit):
    n=list(m)
    n[j]^=bit
    return [(tuple(n),p,1)]
def middle(m,s,p,U,frame):
    t,x,a,u,b,v,_,_=p
    c=m[2]
    if frame=='A':
        ta,tb,tx=8,12-8*c,10-4*c
        xx=1-2*c
    else:
        ta,tb,tx=4+8*c,8,6+4*c
        xx=2*c-1
    if t==ta and a==8 and x==u:return local(m,p,0,U[0])
    if t==tb and b==8 and x==v:return local(m,p,1,U[1])
    if t==tx and x==xx%19:
        return flip(m,p,0,1-m[1]) if c else flip(m,p,1,m[0])
    return [(m,p,1)]
def steps(v,U,frame):
    routes=[path(A if frame=='A' else B,c) for c in (0,1)]
    hist=[v]
    for j in range(4):
        v=wire(v,lambda c,s,p:move(p,routes[c][j],routes[c][j+1]))
        hist.append(v)
        v=act(v,lambda m,s,p:middle(m,s,p,U,frame))
        hist.append(v)
    return hist
def advance(v,f,g):
    return wire(v,lambda c,s,p:move(p,f(s),g(s)))
def at(t):
    return lambda s:dock(t)
def visit(t):
    def dest(s):
        u=t+s
        x=6+2*s
        return (u,x,u,0,u,0,u,x)
    return dest
def call(v,f,t,op):
    g=visit(t)
    v=advance(v,f,g)
    def triggered(m,s,p):
        tt,x,_,_,_,_,l,w=p
        if tt==l==t+s and x==w==6+2*s:return local(m,p,2,op)
        return [(m,p,1)]
    return act(v,triggered)
def circuit(v,U):
    v=advance(call(v,at(0),1,U[2]),visit(1),at(3))
    a,b=steps(v,U,'A'),steps(v,U,'B')
    for first,second in zip(a,b):
        check(close(chart(first),second))
    check(close(a[-1],b[-1]))
    adj=tuple(tuple(z.conjugate() for z in row) for row in zip(*U[2]))
    def finish(v):
        v=advance(call(v,at(13),14,adj),visit(14),at(16))
        v=act(v,lambda m,s,p:flip(m,p,2,(1-m[0])*m[1]) if p==dock(16) else [(m,p,1)])
        return advance(call(v,at(16),17,U[2]),visit(17),at(20))
    va,vb=finish(a[-1]),finish(b[-1])
    check(close(va,vb))
    return vb

def w(o):
    a,b,c=o
    return (1-b)*c,a*(1-c),(1-a)*b
def bare(v,U):
    def columns(m,s,p):
        for n in product(range(2),repeat=6):
            z=prod(U[j][2*n[j]+n[j+3]][2*(m[j]^w(n[:3])[j])+m[j+3]] for j in range(3))
            yield n,dock(20),z
    return act(v,columns)
def fourier(j):
    return [[.5*1j**((a*b+a*(j+1)+b*b*j)%4) for b in range(4)] for a in range(4)]
U=[fourier(j) for j in range(3)]
for m in product(range(2),repeat=6):
    for s in (0,1):
        v={(m,s,dock(0)):1}
        check(close(circuit(v,U),bare(v,U)))
v={(m,s,dock(0)):1j**(s+sum(m))/128**.5 for m in product(range(2),repeat=6) for s in (0,1)}
out=circuit(v,U)
check(close(out,bare(v,U)))
check(abs(sum(abs(z)**2 for z in out.values())-1)<1e-11)
for (m,s,p),amp in out.items():
    check(p==dock(20))
    if s==0:check(abs(out.get((m,1,p),0)-1j*amp)<1e-11)
print("128 columns and coherent offset state agree with bare amplitudes")
swap=[[int(a==2*(b%2)+b//2) for b in range(4)] for a in range(4)]
for x in product(range(2),repeat=3):
    v={((0,0,0)+x,s,dock(0)):2**-.5 for s in range(2)}
    check(close(circuit(v,[swap]*3),{(x+w(x),s,dock(20)):2**-.5 for s in range(2)}))
print("all 8 setting triples recorded, both offsets retained")
# Negative controls. A broken station or clock must disable the encounter.
m=(0,0,0,1,0,0)
good=A[0][0]
check([(n,z) for n,q,z in middle(m,0,good,[swap]*3,'A') if z]==[((1,0,0,0,0,0),1)])
for i in (2,3):
    p=list(good)
    p[i]+=1
    p=tuple(p)
    check(list(middle(m,0,p,[swap]*3,'A'))==[(m,p,1)])
p=norm(B[0][0])
check(list(middle(m,0,p,[swap]*3,'A'))==[(m,p,1)])
print("missed encounters detected for wrong reading, position and chart")
