# SPDX-License-Identifier: Apache-2.0
"""Exact tensor contractions and fixed-scheme tadpole reduction for proof.md."""
import sympy as sp

D, M, s, d, y, n = sp.symbols('D M s d y n')
a, b, c, Q = sp.symbols('a b c Q')
A, B, C, alpha, beta = sp.symbols('A B C alpha beta')
half = sp.Rational(1, 2)


def equal(lhs, rhs):
    assert sp.cancel(lhs - rhs) == 0, (lhs, rhs)


def exchange(m, n, uv, rt, ur, vt, ut, vr):
    """T_m(u,v) P T_n(r,t) plus the two dilaton vertices, masses squared."""
    h, g = uv + m, rt + n
    tr1, tr2 = 2*uv - D*h, 2*rt - D*g  # traces of T/2
    bare = 2*(ur*vt + ut*vr) - 2*h*rt - 2*g*uv + D*h*g
    return sp.factor(4*(bare + (4*m*n - tr1*tr2)/(D-2)))


def contact(m, uv):
    """T P (-2 eta) plus the dilaton contact."""
    tr = 2*(2*uv - D*(uv + m))
    return sp.factor((4*tr + 16*m)/(D-2))


# Left pair has mass squared M, K^2=s. Right current p,-K-p, p^2=n.
# K.p=w, (h_a-h_b).p=y. At d=0 this also checks four-point matching.
w = (d-s)/2
hp, gp = (w+y)/2, (w-y)/2
current = exchange(M, n, s/2-M, -w-n, hp, -s/2-gp, -s/2-hp, gp)
equal(4*y**2-current, (s-d)**2)
equal(contact(M, s/2-M), -4*s)
d1, d2, f, s1, s2 = sp.symbols('d1 d2 f s1 s2')
pair_gap = sum(((4*y**2-current)/s/d).subs(d, i) for i in (d1, d2, f))
pair_gap -= contact(M, s/2-M)/s
leftover = pair_gap - (s/d1 + s/d2 - 2*beta)
leftover = sp.cancel(leftover.subs(d2, s-f-d1))
equal(leftover, s/f - 1 + 2*beta)
W5 = 4*M + alpha*f
V5 = sp.cancel(sum(leftover.subs(s, i) for i in (s1, s2, 4*M+f-s1-s2))-W5/f)
equal(V5, -2 + 6*beta - alpha)
print('five-point rematch:', V5)

# q^2=Q, k=l-q, q.k=z. Light vertex p_1,-l-p_1.
z = (a-Q-c-M)/2
T = exchange(M, 0, z, (a-b)/2, -Q/2, -(c+M+b)/2,
             (c+M-a)/2, (b-a+Q)/2).subs(Q, M)
E = contact(M, z).subs(Q, M)
H = exchange(M, M, z, z, Q, c+M, z, z)
equal(T, 4*M*(M-a+b+c))
equal(E, -4*(a-c))
equal(H, 16*M*Q-8*M*a+8*(M+Q)*c)
print('triangle, contact bubble, self-energy numerators:', T, E, H)

# Rational reduction of scalar denominators. Keys are powers of (a,b,c)
# *after* including propagators. c>=0 leaves only scaleless massless integrals.
# Feynman x weights x^(D/2-2) give <1-x> for k on the zero-invariant bubble.
k_fraction = sp.cancel(1 - (D/2-1)/(D/2))
equal(k_fraction, 2/D)
values = {(-1,-1,-1): C, (0,-1,-1): A/M, (-1,0,-1): B,
          (0,0,-1): A, (1,-1,-1): (2*M-M*k_fraction)*A/M}


def reduce_loop(integrand):
    total = 0
    for term in sp.Add.make_args(sp.expand(integrand)):
        powers = tuple(term.as_powers_dict().get(i, 0) for i in (a, b, c))
        if powers[2] >= 0:
            continue
        total += sp.cancel(term/(a**powers[0]*b**powers[1]*c**powers[2]))*values[powers]
    return sp.expand(total)


vertex = reduce_loop(2*T/(a*b*c) + E/(a*c) + 2*(a-beta*b)/(b*c) + V5/(2*c))
equal(vertex, 8*M**2*C + 8*M*B + (-9-4/D+beta-alpha/2)*A)
Wh = 4*M + alpha*(2*(Q-M)+2*c)
Ulight = -2*beta*Q
heavy = reduce_loop(H/(a*c)+Wh/(2*c))
light = reduce_loop(Ulight/(2*c))
equal(heavy, 16*M*Q*B + (-6*M + alpha*(Q-M))*A)
equal(light, -beta*Q*A)
equal(heavy.subs({Q:M, B:(D-2)*A/(2*(D-3)*M)}), 2*(D+1)*M*A/(D-3))
# B means B_0(Q;0,M), hence B'(M)=-B(M)/(2M).
heavy_prime = (sp.diff(heavy, Q)-sp.diff(heavy, B)*B/(2*M)).subs(Q, M)
light_prime = sp.diff(light, Q)
equal(heavy_prime, 8*M*B + alpha*A)
legs = half*heavy_prime + 2*half*light_prime
result = sp.expand(vertex+legs)
equal(result, 8*M**2*C + 12*M*B - (9+4/D)*A)
squared = 8*M**2*C + 12*M*B - (sp.Rational(17, 2)+4/D)*A
equal(result-squared, -half*A)
print('1PI A coefficient:', vertex.coeff(A))
print('heavy and individual light half-residue A coefficients:',
      heavy_prime.coeff(A)/2, light_prime.coeff(A)/2)
print('massive sum:', result)
print('difference from the squared-graph prescription:', sp.expand(result-squared))
