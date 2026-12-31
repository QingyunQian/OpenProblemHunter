"""Two-particle projected hard-collinear integrands, Feynman gauge.
Adapted from the calculation for PC-15887. This is an integrand-level
matching diagnostic, not the renormalized form factor.
"""
import sys, time
import sympy as sp

t0 = time.time()
D, eps, m, E, om, x, ag = sp.symbols("D eps m E om x ag")
om1, om2 = sp.symbols("om1 om2", positive=True)
L, Lp, L1, L12 = sp.symbols("L Lp L1 L12")
l2, nl, nbl = sp.symbols("l2 nl nbl")
H0, H1, H2, H3 = sp.symbols("H0 H1 H2 H3")
s_sym = sp.Symbol("s", positive=True)
def mul_par(p1, p2):
    a0, an, anb, annb = p1; b0, bn, bnb, bnnb = p2
    return (a0*b0 + 4*anb*bn, a0*bn + an*b0 + 4*annb*bn, a0*bnb + anb*b0 + 4*anb*bnnb, a0*bnnb + an*bnb - anb*bn + annb*b0 + 4*annb*bnnb)

def par_on_ub(p):
    a0, an, anb, annb = p
    return (a0 + 2*an + 4*annb, -an + anb - 2*annb)

def reduce_perp(tokens, dp):
    terms = {tuple(tokens): sp.Integer(1)}; prot = {"mu", "nu"}
    while True:
        ch = False; nt = {}
        for toks, c in terms.items():
            if c == 0: continue
            dum = [t for t in toks if t not in prot]
            if not dum: nt[toks] = nt.get(toks, 0) + c; continue
            ch = True; d = min(dum); i1 = toks.index(d); i2 = toks.index(d, i1+1)
            if i2 == i1 + 1: nt[toks[:i1]+toks[i2+1:]] = nt.get(toks[:i1]+toks[i2+1:], 0) + c*dp
            else:
                y = toks[i1+1]
                nt[toks[:i1]+toks[i1+2:i2]+(y,)+toks[i2+1:]] = nt.get(toks[:i1]+toks[i1+2:i2]+(y,)+toks[i2+1:], 0) + 2*c
                nt[toks[:i1]+(y,d)+toks[i1+2:]] = nt.get(toks[:i1]+(y,d)+toks[i1+2:], 0) - c
        terms = {k: sp.expand(v) for k, v in nt.items() if v != 0}
        if not ch: break
    rg = rA = sp.Integer(0)
    for toks, c in terms.items():
        if toks == ("nu", "mu"): rg += c; rA += c
        elif toks == ("mu", "nu"): rg += c; rA -= c
        else: raise ValueError(toks)
    return sp.expand(rg), sp.expand(rA)

def mul_elem(e1, e2):
    out = {}
    for T1, P1 in e1.items():
        for T2, P2 in e2.items():
            sgn = -1 if (len(T2) % 2 == 1) else 1
            P = mul_par((P1[0], sgn*P1[1], sgn*P1[2], P1[3]), P2); T = T1 + T2
            if T not in out: out[T] = [0,0,0,0]
            for i in range(4): out[T][i] += P[i]
    return {T: tuple(v) for T, v in out.items() if any(vi != 0 for vi in v)}

def scale_elem(s, e): return {T: tuple(s*vi for vi in P) for T, P in e.items()}
def add_elem(*es):
    out = {}
    for e in es:
        for T, P in e.items():
            if T not in out: out[T] = [0,0,0,0]
            for i in range(4): out[T][i] += P[i]
    return {T: tuple(v) for T, v in out.items() if any(vi != 0 for vi in v)}
def prod_elem(lst):
    r = ONE
    for e in lst: r = mul_elem(r, e)
    return r

ONE  = {(): (sp.Integer(1),0,0,0)}
NSL  = {(): (0,sp.Integer(1),0,0)}
NBSL = {(): (0,0,sp.Integer(1),0)}
VSL  = {(): (0,sp.Rational(1,2),sp.Rational(1,2),0)}
LSL  = {(): (0,nbl/2,nl/2,0), ("lp",): (sp.Integer(1),0,0,0)}
GMU  = {("mu",): (sp.Integer(1),0,0,0)}
GNU  = {("nu",): (sp.Integer(1),0,0,0)}
GA_P = {("a",): (sp.Integer(1),0,0,0)}

def contract_feyn(L_l, M_l, R_l):
    L0 = prod_elem(L_l); M0 = prod_elem(M_l); R0 = prod_elem(R_l)
    return add_elem(scale_elem(sp.Rational(1,2), prod_elem([L0, NSL, M0, NBSL, R0])),
                    scale_elem(sp.Rational(1,2), prod_elem([L0, NBSL, M0, NSL, R0])),
                    prod_elem([L0, GA_P, M0, GA_P, R0]))

def sym_lp(T, lp2, dp):
    n = T.count("lp")
    if n % 2 == 1: return []
    if n == 0: return [(sp.Integer(1), T)]
    if n == 2: return [(lp2/dp, tuple("b" if t=="lp" else t for t in T))]
    if n == 4:
        idx = [i for i, t in enumerate(T) if t=="lp"]; w4 = lp2**2/(dp*(dp+2)); out = []
        for (p1,p2),(q1,q2) in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
            Tl = list(T); Tl[idx[p1]]="b1"; Tl[idx[p2]]="b1"; Tl[idx[q1]]="b2"; Tl[idx[q2]]="b2"
            out.append((w4, tuple(Tl)))
        return out
    raise ValueError(n)

def proj_Mplus(elem):
    """Exact projection onto M_+ = P_+ (n/2) g5: FA = c1 + 2*c2, FV = c3 + 2*c4."""
    lp2 = l2 - nl*nbl; dp = D - 2
    c1 = c2 = c3 = c4 = sp.Integer(0)
    for T, P in elem.items():
        p1, pnb = par_on_ub(P)
        for sc, Ts in sym_lp(T, lp2, dp):
            rg, rA = reduce_perp(Ts, dp)
            c1 += sc*rg*p1; c2 += sc*rg*pnb; c3 += sc*rA*p1; c4 += sc*rA*pnb
    return sp.expand(c1 + 2*c2), sp.expand(c3 + 2*c4)

def g_rat(z0, bz):
    d = int(sp.simplify(z0 - bz))
    return sp.Integer(1) if d==0 else (sp.rf(bz, d) if d>0 else 1/sp.rf(z0, -d))

def K_ex(a, b, c):
    if a <= 0 or b <= 0: return sp.Integer(0)
    return sp.cancel(sp.Integer(-1)**(a+b+c)*s_sym**(2-a-b)/(2*E)**c
                     * g_rat(a+b-2+eps, 1+eps)*g_rat(2-eps-a-c, 1-eps)*g_rat(2-eps-b, 1-eps)
                     * g_rat(1-2*eps, 4-2*eps-a-b-c) / (sp.factorial(a-1)*sp.factorial(b-1)))

mK4 = {}
def K4(a0, a1, b, c):
    if (a0,a1,b,c) in mK4: return mK4[(a0,a1,b,c)]
    if b <= 0 or a0 <= 0: res = sp.Integer(0)
    elif a1 == 0: res = K_ex(a0, b, c)
    elif a1 < 0: res = sp.cancel(sum(sp.binomial(-a1,j)*(-om)**j*K4(a0-(-a1-j),0,b,c-j) for j in range(-a1+1)))
    else: res = sp.cancel((K4(a0-1,a1,b,c+1) - K4(a0,a1-1,b,c+1))/om)
    mK4[(a0,a1,b,c)] = res; return res

subs_H = {l2: H0, nl: H3, nbl: (H2 - H0 + om*H3 + s_sym)/(2*E)}
def eval_HC(expr, a0, a1, b, c):
    if expr == 0: return sp.Integer(0)
    clr = D*(D-2)*(2*E)**5*om**4*m**3
    poly = sp.expand(clr*expr.subs(subs_H))
    if poly == 0: return sp.Integer(0)
    tot = sum(coeff*K4(a0-p0,a1-p1,b-p2,c-p3) for (p0,p1,p2,p3), coeff in sp.Poly(poly,H0,H1,H2,H3).terms())
    return sp.cancel((tot/clr).subs({D: 4-2*eps, s_sym: 2*E*om}))

ms_HC = (1 - eps*Lp + eps**2*Lp**2/2) * (1 - eps**2*sp.pi**2/12)
def exp_HC_ratio(expr):
    ser = sp.series(expr * ms_HC, eps, 0, 1).removeO()
    return sp.cancel(ser.coeff(eps,-2)), sp.cancel(ser.coeff(eps,-1)), sp.cancel(sp.expand(ser.coeff(eps,0)))
p_sl = scale_elem(E, NBSL); k0_sl = scale_elem(om/2, NSL)
lmk0 = add_elem(LSL, scale_elem(-1, k0_sl))
b0_num = add_elem(scale_elem(m, ONE), scale_elem(m, VSL), LSL)
pmk = add_elem(p_sl, scale_elem(-1, k0_sl))
pmkl = add_elem(pmk, LSL)
kn = sp.Symbol("kn")
A1_kn = add_elem(
    contract_feyn([GNU, scale_elem(-kn/2, NBSL)], [pmkl, GMU, b0_num], []),
    contract_feyn([GNU, pmk], [scale_elem(-kn/2, NBSL), GMU, b0_num], []),
)
A1_0_el = contract_feyn([GNU, pmk], [pmkl, GMU, b0_num], [])
A2_kn = add_elem(
    contract_feyn([], [scale_elem(-kn/2, NBSL), GNU, pmkl], [pmk, GMU]),
    contract_feyn([], [lmk0, GNU, scale_elem(-kn/2, NBSL)], [pmk, GMU]),
    contract_feyn([], [lmk0, GNU, pmkl], [scale_elem(-kn/2, NBSL), GMU]),
)
A2_0_el = contract_feyn([], [lmk0, GNU, pmkl], [pmk, GMU])
A3_kn = add_elem(
    contract_feyn([GNU, scale_elem(-kn/2, NBSL)], [pmkl], [pmk, GMU]),
    contract_feyn([GNU, pmk], [scale_elem(-kn/2, NBSL)], [pmk, GMU]),
    contract_feyn([GNU, pmk], [pmkl], [scale_elem(-kn/2, NBSL), GMU]),
)
A3_0_el = contract_feyn([GNU, pmk], [pmkl], [pmk, GMU])
A4_kn = add_elem(
    contract_feyn([], [scale_elem(-kn/2, NBSL), GNU, pmkl, GMU, b0_num], []),
    contract_feyn([], [lmk0, GNU, scale_elem(-kn/2, NBSL), GMU, b0_num], []),
)
A4_0_el = contract_feyn([], [lmk0, GNU, pmkl, GMU, b0_num], [])

sh_kn = kn * (nbl - om)
def ev_kn_all():
    f1A, f1V = proj_Mplus(A1_0_el); d1A, d1V = proj_Mplus(A1_kn)
    f2A, f2V = proj_Mplus(A2_0_el); d2A, d2V = proj_Mplus(A2_kn)
    f3A, f3V = proj_Mplus(A3_0_el); d3A, d3V = proj_Mplus(A3_kn)
    f4A, f4V = proj_Mplus(A4_0_el); d4A, d4V = proj_Mplus(A4_kn)
    s1 = -2*E*om
    def run_ch(f1,d1,f2,d2,f3,d3,f4,d4):
        r1 = eval_HC((d1 + f1*kn/(2*E))/(s1*m), 1,0,1,1) + eval_HC(f1*sh_kn/(s1*m), 1,0,2,1)
        r2 = eval_HC((d2 + f2*kn/(2*E))/s1, 1,1,1,0) + eval_HC(f2*sh_kn/s1, 1,2,1,0) + eval_HC(f2*sh_kn/s1, 1,1,2,0)
        r3 = eval_HC((d3 + f3*kn/E)/s1**2, 1,0,1,0) + eval_HC(f3*sh_kn/s1**2, 1,0,2,0)
        r4 = eval_HC(d4/m, 1,1,1,1) + eval_HC(f4*sh_kn/m, 1,2,1,1) + eval_HC(f4*sh_kn/m, 1,1,2,1)
        return [sp.cancel(sp.series(r, om, 0, 0).removeO().coeff(om, -1) / (kn/(2*E))) for r in (r1,r2,r3,r4)]
    rA = run_ch(f1A,d1A,f2A,d2A,f3A,d3A,f4A,d4A)
    rV = run_ch(f1V,d1V,f2V,d2V,f3V,d3V,f4V,d4V)
    return rA, rV

GKP = {("k",): (sp.Integer(1),0,0,0)}
LSLP = {("lp",): (sp.Integer(1),0,0,0)}
lp2_expr = l2 - nl*nbl
dp_expr = D - 2

A1_1lkp = add_elem(
    contract_feyn([GNU, scale_elem(-1, LSLP)], [pmkl, GMU, b0_num], []),
    contract_feyn([GNU, pmk], [scale_elem(-1, LSLP), GMU, b0_num], []),
)
A1_2kp = contract_feyn([GNU, GKP], [GKP, GMU, b0_num], [])

A2_1lkp = add_elem(
    contract_feyn([], [scale_elem(-1, LSLP), GNU, pmkl], [pmk, GMU]),
    contract_feyn([], [lmk0, GNU, scale_elem(-1, LSLP)], [pmk, GMU]),
    contract_feyn([], [lmk0, GNU, pmkl], [scale_elem(-1, LSLP), GMU]),
)
A2_2kp = add_elem(
    contract_feyn([], [GKP, GNU, GKP], [pmk, GMU]),
    contract_feyn([], [GKP, GNU, pmkl], [GKP, GMU]),
    contract_feyn([], [lmk0, GNU, GKP], [GKP, GMU]),
)

A3_1lkp = add_elem(
    contract_feyn([GNU, scale_elem(-1, LSLP)], [pmkl], [pmk, GMU]),
    contract_feyn([GNU, pmk], [scale_elem(-1, LSLP)], [pmk, GMU]),
    contract_feyn([GNU, pmk], [pmkl], [scale_elem(-1, LSLP), GMU]),
)
A3_2kp = add_elem(
    contract_feyn([GNU, GKP], [GKP], [pmk, GMU]),
    contract_feyn([GNU, GKP], [pmkl], [GKP, GMU]),
    contract_feyn([GNU, pmk], [GKP], [GKP, GMU]),
)

A4_1lkp = add_elem(
    contract_feyn([], [scale_elem(-1, LSLP), GNU, pmkl, GMU, b0_num], []),
    contract_feyn([], [lmk0, GNU, scale_elem(-1, LSLP), GMU, b0_num], []),
)
A4_2kp = contract_feyn([], [GKP, GNU, GKP, GMU, b0_num], [])

def ev_kp2():
    f1A, f1V = proj_Mplus(A1_0_el); l1A, l1V = proj_Mplus(A1_1lkp); q1A, q1V = proj_Mplus(A1_2kp)
    f2A, f2V = proj_Mplus(A2_0_el); l2A, l2V = proj_Mplus(A2_1lkp); q2A, q2V = proj_Mplus(A2_2kp)
    f3A, f3V = proj_Mplus(A3_0_el); l3A, l3V = proj_Mplus(A3_1lkp); q3A, q3V = proj_Mplus(A3_2kp)
    f4A, f4V = proj_Mplus(A4_0_el); l4A, l4V = proj_Mplus(A4_1lkp); q4A, q4V = proj_Mplus(A4_2kp)
    s1 = -2*E*om
    def run_ch(f1,l1,q1, f2,l2p,q2, f3,l3,q3, f4,l4,q4):
        r1 = (eval_HC(f1/(s1*m*2*E*om), 1,0,1,1)
            - eval_HC(f1/(s1*m), 1,0,2,1)
            + eval_HC(4*lp2_expr/dp_expr * f1/(s1*m), 1,0,3,1)
            + eval_HC(2/dp_expr * l1/(s1*m), 1,0,2,1)
            + eval_HC(1/dp_expr * q1/(s1*m), 1,0,1,1))
        r2 = (eval_HC(f2/(s1*2*E*om), 1,1,1,0)
            - eval_HC(f2/s1, 1,2,1,0) - eval_HC(f2/s1, 1,1,2,0)
            + eval_HC(4*lp2_expr/dp_expr * f2/s1, 1,3,1,0)
            + eval_HC(4*lp2_expr/dp_expr * f2/s1, 1,1,3,0)
            + eval_HC(4*lp2_expr/dp_expr * f2/s1, 1,2,2,0)
            + eval_HC(2/dp_expr * l2p/s1, 1,2,1,0) + eval_HC(2/dp_expr * l2p/s1, 1,1,2,0)
            + eval_HC(1/dp_expr * q2/s1, 1,1,1,0))
        r3 = (eval_HC(2*f3/(s1**2*2*E*om), 1,0,1,0)
            - eval_HC(f3/s1**2, 1,0,2,0)
            + eval_HC(4*lp2_expr/dp_expr * f3/s1**2, 1,0,3,0)
            + eval_HC(2/dp_expr * l3/s1**2, 1,0,2,0)
            + eval_HC(1/dp_expr * q3/s1**2, 1,0,1,0))
        r4 = (- eval_HC(f4/m, 1,2,1,1) - eval_HC(f4/m, 1,1,2,1)
            + eval_HC(4*lp2_expr/dp_expr * f4/m, 1,3,1,1)
            + eval_HC(4*lp2_expr/dp_expr * f4/m, 1,1,3,1)
            + eval_HC(4*lp2_expr/dp_expr * f4/m, 1,2,2,1)
            + eval_HC(2/dp_expr * l4/m, 1,2,1,1) + eval_HC(2/dp_expr * l4/m, 1,1,2,1)
            + eval_HC(1/dp_expr * q4/m, 1,1,1,1))
        return [sp.cancel(sp.series(2*E*om**2 * r, om, 0, 1).removeO().coeff(om, 0)) for r in (r1,r2,r3,r4)]
    rA = run_ch(f1A,l1A,q1A, f2A,l2A,q2A, f3A,l3A,q3A, f4A,l4A,q4A)
    rV = run_ch(f1V,l1V,q1V, f2V,l2V,q2V, f3V,l3V,q3V, f4V,l4V,q4V)
    return rA, rV


def leading(ch):
    s1=-2*E*om
    f1,f2,f3,f4=[proj_Mplus(u)[ch] for u in (A1_0_el,A2_0_el,A3_0_el,A4_0_el)]
    amps=[eval_HC(f1/(s1*m),1,0,1,1),eval_HC(f2/s1,1,1,1,0),
          eval_HC(f3/s1**2,1,0,1,0),eval_HC(f4/m,1,1,1,1)]
    return [sp.cancel(sp.series(q,om,0,0).removeO().coeff(om,-1)) for q in amps]
if __name__=='__main__':
    assert all(sp.cancel(t/(-2*E*om)-1/om)==0 for t in proj_Mplus(prod_elem([GNU,pmk,GMU])))
    pieces=((leading(0),leading(1)),ev_kn_all(),ev_kp2())
    answer=[]
    for label,(ax,vec) in zip(('p','n','g'),pieces):
        print(label)
        for j,(a,b) in enumerate(zip(ax,vec),1):
            print('  A%d'%j,sp.factor(a),sp.factor(b))
        assert sp.cancel(sum(ax)-sum(vec))==0
        answer.append(sp.factor(sum(ax)))
        print('sum',answer[-1])
    p,n,g=answer
    assert all(not item.has(sp.Float) for item in answer)
    print('longitudinal coefficient',exp_HC_ratio(n))
    print('transverse minus leading',exp_HC_ratio(sp.cancel(g-p)))
    print('restricted difference',sp.factor(g-n-p),exp_HC_ratio(sp.cancel(g-n-p)))
    assert sp.cancel((g-n-p)*eps*(1-eps)*(1-2*eps)-(1-2*eps**2))==0

    # Direct three-denominator parameter integration, independent of K4 recurrence.
    # This includes negative a1 or c from contractions by continuation.
    def simplex(a0,a1,b,c):
        if a0<=0 or b<=0: return sp.Integer(0)
        a=a0+a1+b
        return sp.cancel(sp.Integer(-1)**(a+c)*s_sym**(2-a)/(2*E)**c
            *g_rat(a-2+eps,1+eps)
            *g_rat(2-eps-a1-b,1-eps)
            *g_rat(2-eps-a0-a1-c,1-eps)
            *g_rat(1-2*eps,4-2*eps-a-c)/(sp.factorial(a0-1)*sp.factorial(b-1)))
    for key,val in mK4.items():
        assert sp.cancel((val-simplex(*key)).subs(s_sym,2*E*om))==0,key
    print("master integral index tuples checked",len(mK4))
    # In the signed transverse invariant z=k_perp^2, on-shell k_n=-z/omega.
    z,eta,u=sp.symbols("z eta u")
    raw=g*z+n*om*kn
    assert sp.cancel(raw.subs(kn,-z/om)-(g-n)*z)==0
    assert sp.cancel((raw+eta*(z+om*kn)).subs(kn,-z/om)-(g-n)*z)==0
    print("coefficient invariant in free two-parton EOM quotient")
