# SPDX-License-Identifier: Apache-2.0
"""Compile the adaptive trees to local Clifford gates and replay every Bell input."""
from fractions import Fraction as Q
import itertools, json

def sp(a,b):
    return sum(((a>>(j^1))&1)*((b>>j)&1) for j in range(12))%2
def gate(x,g):
    op,i,*arg=g
    a,b=(x>>(2*i))&1,(x>>(2*i+1))&1
    if op=="H":
        return x^((3*(a^b))<<(2*i))
    if op=="S":
        return x^(a<<(2*i+1))
    assert op=="CX" and len(arg)==1
    j=arg[0]
    assert i!=j
    return x^(a<<(2*j))^(((x>>(2*j+1))&1)<<(2*i+1))

def compile_check(label,n):
    assert 1<=label<4**n
    pos=(label&-label).bit_length()-1
    mate=1<<(pos^1)
    # Ordered basis of the quotient, followed by X,Z of the pair to be removed.
    columns=[(1<<j)^(sp(1<<j,label)*mate) for j in range(2*n)
             if j//2!=pos//2]+[mate,label]
    for i,a in enumerate(columns):
        for j,b in enumerate(columns):
            assert sp(a,b)==int(i==(j^1))
    gates=[]
    def do(*g):
        gates.append(list(g))
        columns[:]=[gate(v,g) for v in columns]
    def letter(i,j):
        return (columns[i]>>(2*j))&3
    def turnX(i,j):
        v=letter(i,j)
        if v==2:do("H",j)
        if v==3:do("S",j)
    for i in range(n):
        for j in range(i,n):turnX(2*i,j)
        if not letter(2*i,i):
            a=next(j for j in range(i+1,n) if letter(2*i,j))
            do("CX",a,i)
        for j in range(i+1,n):
            if letter(2*i,j):do("CX",i,j)
        assert columns[2*i]==1<<(2*i)
        for j in range(i+1,n):
            if letter(2*i+1,j):
                turnX(2*i+1,j)
                do("H",j)
                do("CX",j,i)
        if letter(2*i+1,i)==3:
            do("H",i)
            do("S",i)
            do("H",i)
        assert columns[2*i+1]==1<<(2*i+1)
    assert columns==[1<<j for j in range(2*n)]
    return gates

def compile_tree(name):
    tree={}
    for line in open(name+".txt"):
        path,mode,code=line.split()
        n=7-len(path)
        assert 1<=n<=6 and path not in tree
        t=int(code)
        if n>1:
            assert mode=="measure"
            tree[path]={"gates":compile_check(t,n),"remove":n-1}
        else:
            assert mode=="end" and -1<=t<4
            tree[path]={"leaf":("abort","I","X","Z","Y")[1+t]}
    assert len(tree)==63
    return tree

def replay(tree):
    P=J=0
    for labels in itertools.product(range(4),repeat=6):
        mass=27**labels.count(0)
        x=sum(a<<(2*j) for j,a in enumerate(labels))
        path="r"
        for n in range(6,1,-1):
            node=tree[path]
            assert node["remove"]==n-1
            for g in node["gates"]:
                assert all(0<=i<n for i in g[1:])
                x=gate(x,g)
            path+=str((x>>(2*n-2))&1)
            x%=4**(n-1)
        leaf=tree[path]["leaf"]
        if leaf=="abort":continue
        P+=mass
        if ("I","X","Z","Y")[x]==leaf:J+=mass
    return P,J

def main():
    data={name:compile_tree(name) for name in ("low","high")}
    with open("gates.json","w") as f:json.dump(data,f,indent=1)
    trees=json.load(open("gates.json"))
    counts=[replay(trees[name])for name in ("low","high")]
    print("gate replay for each of 4096 inputs per tree",counts)
    (a,b),(c,d)=counts
    assert counts==[(679704704,674782528),(688746304,681410720)]
    A,B=282550,207131
    C=A*b-B*a
    assert C==A*d-B*c==49871888242176
    q=Q(100*b-99*a,100*b-99*a+99*c-100*d)
    assert 0<q<1
    P=((1-q)*a+q*c)/30**6
    J=((1-q)*b+q*d)/30**6
    print("probability low",1-q,"high",q)
    print("P",P,float(P),"J",J,"conditional",J/P)
    assert J/P==Q(99,100)
    assert P==Q(100*C,30**6*(99*A-100*B))
    curve=[tuple(map(int,line.split(","))) for line in open("frontier.csv").read().splitlines()[1:]]
    assert max(A*j-B*p for p,j in curve)==C
    assert all(y[0]>x[0] for x,y in zip(curve,curve[1:]))
    for x,y,z in zip(curve,curve[1:],curve[2:]):
        assert (y[1]-x[1])*(z[0]-y[0])>(z[1]-y[1])*(y[0]-x[0])
    print("OK")

if __name__=="__main__":
    main()
