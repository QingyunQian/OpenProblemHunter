"""Exact certificate for PC-90398. Python + SymPy. No numerical tolerances."""
from itertools import permutations,product
import sympy as s
from sympy.polys.rings import ring
A,c,C,U,V,L,D,W,t,T=s.symbols('A c C U V L D W t T')
var=(A,c,C,U,V,L,D,W)
M={2: 24*(2018*A + 369*c),
   3: 24*(25327*U - 21087*V + 1944*W),
   4: 72*(2036162*A**2 + 1489284*A*c + 41094*C - 97974*L + 65259*c**2),
   5: 120*(25554943*A*U - 42553566*A*V + 7845984*A*W - 305289*D + 18691326*U*c - 6495066*V*c + 478224*W*c),
   6: 24*(20033534322*A**3 + 33810470010*A**2*c + 2550783150*A*C + 1633613265*A*L + 5926169790*A*c**2 + 189881901*C*c - 1034642970*L*c + 255670129*U**2 - 4599286245*U*V + 984713760*U*W + 590481495*V**2 - 273287520*V*W + 4622589*W**2 + 116654580*c**3),
   7: 504*(25784937487*A**2*U - 76235617341*A**2*V + 19791494640*A**2*W + 47148869835*A*U*c - 32767607970*A*V*c + 4825280160*A*W*c + 6744121695*C*U - 287241309*C*V + 105640848*C*W - 49164489*D*c + 4674703851*L*U - 1540183005*L*V - 317435760*L*W + 8264073465*U*c**2 - 1858644549*V*c**2 + 101109384*W*c**2),
   8: 24*(68426686016694*A**4 + 206986476614904*A**3*c + 31029065739756*A**2*L + 83713074453540*A**2*c**2 + 26518912373520*A*C*c - 1328869202220*A*L*c + 2063769281288*A*U**2 - 51975613997496*A*U*V + 13910066573760*A*U*W + 20670856640595*A*V**2 - 7720919015040*A*V*W + 6852645157176*A*W**2 - 33385477914*C**2 + 5688368620452*C*L + 268710268968*C*c**2 - 9549334509435*D*U - 6591450388320*D*V - 128140004160*D*W + 5686466346225*L**2 - 1823010600348*L*c**2 + 2641583772828*U**2*c - 18158286256740*U*V*c + 3391354189440*U*W*c + 1992262862772*V**2*c - 612173842560*V*W*c + 18454912020*W**2*c + 62259671277*c**4),
   9: 24*(2224627023278223*A**3*U - 9987257247494652*A**3*V + 3271396020645312*A**3*W + 7193069301123468*A**2*U*c - 8724695595627564*A**2*V*c + 1840371503584320*A**2*W*c + 2086003854286254*A*C*U + 144037192106304*A*C*W + 1487823125715144*A*L*U - 682027274587806*A*L*V + 88920837240480*A*L*W + 3151934147697930*A*U*c**2 - 1417781496555396*A*V*c**2 + 154253285105472*A*W*c**2 + 12631139290197*C*D + 527055350010651*C*U*c - 27893045984967*C*V*c + 5880934609056*C*W*c + 23969596748391*D*L - 3121032887334*D*c**2 + 392941452311604*L*U*c - 37502868867156*L*V*c - 23070623808960*L*W*c - 13066287210017*U**3 - 299195526929076*U**2*V + 41749909385184*U**2*W + 290408022272466*U*V**2 - 250348348887840*U*V*W + 38362681170261*U*W**2 + 219650615007831*U*c**3 - 81026138739609*V**3 + 8564665364640*V**2*W - 2936896080057*V*W**2 - 39194672416731*V*c**3 + 428366955168*W**3 + 1269948419712*W*c**3)}
K=W**2-c**3+3*c*C
relations=[V*L-C*U-A*D,V*D-C*L-A*K,
           L**2-U*D-A*(4*A*C-V**2), D**2-L*K-C*(4*A*C-V**2)]
def need(ok):
    if not ok: raise ArithmeticError("certificate failed")
def verify():
    R,x,y,e,f,g=ring("x,y,e,f,g",s.QQ)
    p=(x,y,-x-y)
    q=(e,f,g)
    cm=sum(b*b for b in q)/3
    z=[b*b-cm for b in q]
    r=(sum(b*b for b in p)/6,cm,sum(b*b for b in z)/6,
       s.prod(p),sum(a*b for a,b in zip(p,z))/3,
       sum(a*a*b for a,b in zip(p,z))/3,sum(a*b*b for a,b in zip(p,z))/3,
       e*f*g)
    def raw(P):
        return s.lambdify(var,P,modules='sympy')(*r)
    for i in relations: need(not raw(i))
    need(raw(K)==s.prod(z))
    def values(axes):
        for a,b,d in permutations(axes):
            base=a*a*p[0]+b*b*p[1]+d*d*p[2]
            for i,j in product((-1,1),repeat=2):
                yield base+i*b*d*e+j*d*a*f+i*j*a*b*g
    for n,H in [(2,3*c),(3,6*W),(4,21*c**2-12*C)]:
        need(sum(v**n for v in values((1,1,1)))==24*raw(H))
    for n in range(2,10):
        need(sum(v**n for v in values((1,3,6)))==raw(M[n]))
    print("Two scans, invariant identities and moment formulas OK")

def num(P):
    a,b=s.fraction(s.cancel(P))
    need(not b.free_symbols)
    return s.expand(a)
def gcdtest(P,Q):
    p,q=[s.Poly(num(a),A,c,domain=s.QQ) for a in (P,Q)]
    need(p.is_homogeneous and q.is_homogeneous)
    G=p.gcd(q)
    print("degrees",p.total_degree(),q.total_degree(),"gcd",G.as_expr())
    need(G.total_degree()==0)

def eliminate():
    k=s.Rational(21087,25327)
    d=(-788029*A+335820*c)/11307
    plus={U:U+k*t,V:V+t,D:D+d*t}
    def diff(P):
        H=s.expand(P.subs(plus))
        return s.expand(s.cancel((H-H.subs(t,-t))/(2*t)))
    for n,w in zip([2,3,4,5],[A,U,L,D]):
        need(diff(M[n])==0 and s.expand(M[n]).coeff(w).is_nonzero)
    P,Q,R,H=[diff(M[n]) for n in range(6,10)]
    need(P.coeff(W).is_nonzero)
    L0=A*d+C*k
    Q0=s.expand(Q.subs(L,L0))
    need(Q0.coeff(C).is_nonzero and s.degree(Q0,C)==1)
    C0=s.cancel(-Q0.subs(C,0)/Q0.coeff(C))
    L0=s.expand(L0.subs(C,C0))
    def clean(F):
        return s.expand(F.subs({L:L0,C:C0,D:-d*V}))
    need(clean(Q)==0)
    for i,j in zip(relations,[L-C*k-A*d,D+d*V,-k*D-d*U+2*A*V,2*d*D+2*C*V]):
        need(s.expand(diff(i)-j)==0)
    lin=[clean(P),clean(R),s.expand(d*U-(2*A+k*d)*V)]
    mat=s.Matrix([[F.coeff(b) for b in (U,V,W)] for F in lin])
    need(all(s.expand(x)==0 for x in mat*s.Matrix([U,V,W])-s.Matrix(lin)))
    gcdtest(C0-d**2,mat.det())
    gcdtest(d,mat.extract([0,1],[0,2]).det())
    def last(F):
        return clean(F).subs({U:0,V:0,W:0}).subs(t**2,T)
    def avg(F):
        a=s.expand(F.subs(plus))
        return last(s.expand((a+a.subs(t,-t))/2))
    b1,b2,b3=[num(a) for a in (avg(relations[1]),avg(relations[2]),last(H))]
    for a in (b1,b2,b3):
        need(a.free_symbols<={A,c,T} and s.degree(a,T)==1)
    gcdtest(s.resultant(b1,b2,T),s.resultant(b1,b3,T))
    print("Divided differences and all projective exclusions OK")

if __name__=='__main__':
    print("SymPy",s.__version__)
    verify()
    eliminate()
