"""Exact local certificate. Python 3, SymPy 1.14."""
import itertools as it
import sympy as S
import json
from pathlib import Path

R=S.Rational
variables=x,y,u,v=S.symbols('x y u v')
points={'A':(0,-1),'B':(0,1),'C':(5,0),'P':(x,y),'Q':(u,v)}
edges='AP BQ BP CP CQ PQ'.split()
def column(e):
    return [(points[e[1-e.index(i)]][d]-points[i][d]) if i in e else 0 for i in 'CPQ' for d in range(2)]
def length(e):
    return sum((i-j)**2 for i,j in zip(*(points[a] for a in e)))
M=S.Matrix([column(e) for e in edges]).T
Z=S.Matrix([0,2,0,0,0,0])
center=list(map(R,['2.07860046652308377','-0.89557841887426977','3.57569763764422033','0.98527684491225857']))
at=dict(zip(variables,center))
def poly(f):
    return S.Poly(f,*variables,domain=S.QQ)
def offset(p):
    return poly(p).shift_list(center)
radius=R(36,1000)
def bound(p):
    q=offset(p)
    c=q.TC()
    a=sum(abs(b)*radius**sum(mon) for mon,b in q.terms() if sum(mon))
    return c-a,c+a
def positive(p,label):
    lo,hi=bound(p)
    if lo<=0:raise ValueError(label,float(lo),float(hi))
def orient(i,j,k):
    a,b=points[i];c,d=points[j];e,f=points[k]
    return (c-a)*(f-b)-(d-b)*(e-a)
def check(ok,*reason):
    if not ok:raise ArithmeticError(*reason)
def proof():
    # Supports, load, and the two local nodes
    for a in 'PQ':
        i,j=points[a]
        for f in [i,5-i,2+j,2-j]:positive(f,'domain')
    signs={}
    for triple in it.combinations(points,3):
        h=orient(*triple)
        z=S.sign(S.sympify(h).subs(at))
        positive(z*h,triple)
    def side(i,j,k):return S.sign(S.sympify(orient(i,j,k)).subs(at))
    for (a,b),(c,d) in it.combinations(edges,2):
        if len({a,b,c,d})==4:
            check(side(a,b,c)==side(a,b,d) or side(c,d,a)==side(c,d,b),'crossing')
    det=M.det()
    D=S.expand(det*S.sign(det.subs(at)))
    positive(D,'determinant')
    B=(M.inv()*D).applyfunc(S.cancel)
    check((M*B-D*S.eye(6)).applyfunc(S.expand)==S.zeros(6),'inverse')
    tau=B*Z
    sig=[S.sign(t.subs(at)) for t in tau]
    print('signs',sig)
    for e,s,t in zip(edges,sig,tau):positive(s*t,e)
    cost=S.Matrix([s*length(e) for e,s in zip(edges,sig)])
    U=B.T*cost
    for e in ['AC','BC','AQ']:
        dot=S.Matrix(column(e)).dot(U)
        for s in [1,-1]:positive(D*length(e)+s*dot,'dual '+e)
    N=S.expand(tau.dot(cost))
    W=N.subs(at)/D.subs(at)
    check(bound(D)[0]>100 and bound(D)[1]<130,'denominator')
    gradlimit=R(2,10**15)
    gap=R(2,10**32)
    lo=R('43.579105575998854953947811171126')
    hi=R('43.579105575998854953947811171127')
    check(lo<W-gap<W<hi,'reported endpoints')
    print('witness volume',W)
    print('strict infimum bracket',lo,hi)
    G=N-W*D
    check(G.subs(at)==0,"center")
    H=S.hessian(G,variables)
    hh=H.subs(at)
    linear=[H.diff(t).subs(at) for t in variables]
    remainder=H-hh-sum(((t-r)*g for t,r,g in zip(variables,center,linear)),S.zeros(4))
    rows=[sum(max(map(abs,bound(remainder[i,j]))) for j in range(4)) for i in range(4)]
    check(max(rows)<12,'remainder row sum')
    print('Hessian remainder row sums < 12')
    for eps in it.product((-radius,radius),repeat=4):
        h=hh+sum((d*g for d,g in zip(eps,linear)),S.zeros(4))-13*S.eye(4)
        check(all(h[:i,:i].det()>0 for i in range(1,5)),'Sylvester signs',eps)
    Hd=S.hessian(D,variables)
    check(all(max(map(abs,bound(q)))<10000 for q in Hd),'D Hessian')
    grad=[G.diff(t).subs(at) for t in variables]
    check(sum(v*v for v in grad)<gradlimit**2,'gradient')
    check(gradlimit**2/200==gap and 40000*gap<1,'gap')
    check(all(abs(a-R(b,1000))+R(35,1000)<radius for a,b in zip(center,[2079,-896,3576,985])),'local leaf inclusion')
    print('PASS: local signs, dual, geometric constraints and 16 positive definite tests')
    def point(i):
        a,b=points[i]
        return [str(S.sympify(a).subs(at)),str(S.sympify(b).subs(at)+R(5,2))]
    data=dict(schema=1,nodes=[point(i) for i in points],bars=[
        [list(points).index(e[0]),list(points).index(e[1]),str((t/D).subs(at))]
        for e,t in zip(edges,tau)])
    return data,W

if __name__=='__main__':
    root=Path(__file__).parent
    data,W=proof()
    import sys
    path=root/'submission'/'truss.json'
    if '--write-example' in sys.argv:
        path.write_text(json.dumps(data,indent=2)+'\n')
    check(json.loads(path.read_text())==data,'witness')
    if '--check-report' in sys.argv:
        r=json.loads((root/'check_output.txt').read_text().splitlines()[-1])
        check(r['valid'] and r['joints']==5 and R(r['volume'])==W,'verifier mismatch')
        check(not r['comparisons'][0]['improves_threshold'] and r['comparisons'][0]['joint_limit']==5,'threshold')
        print('PASS: matching checker volume and expected negative flag')
