"""PC-90149. Finite checks using rational arithmetic on the observed alphabet."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def check(ok, label):
    if not ok:
        raise ValueError(label)


p, q = Q(1, 20), Q(1, 50)
alphabet = tuple(product(range(2), repeat=2))


def block(bit, y):
    n = (bit ^ y[0]) + (bit ^ y[1])
    return q**n * (1-q)**(2-n)


def marginal(y):
    return (1-p)*block(0, y) + p*block(1, y)


def score(y):
    return p*(block(1, y)-block(0, y))/marginal(y)


def hidden_sum(h):
    out = dict.fromkeys(product(alphabet, repeat=2), Q(0))
    c = p*p*(1+h)
    middle = (1-2*p+c, p-c, c)
    for a, b, l, r, u, v in product(range(2), repeat=6):
        n = l+r+u+v
        out[(l ^ a, a ^ r), (u ^ b, b ^ v)] += middle[a+b]*q**n*(1-q)**(4-n)
    return out


def bessel(k, n):
    return sum(Q((-1)**j, 2**(2*j+k)*factorial(j)*factorial(j+k))
               for j in range(n+1))


def line_checks():
    # Exact signed-line collisions, a nearby collision and a cross-pair match.
    T, Lceil, K = 10**10, 24, 24
    def lines(f, v):
        return {(s,j): (s*(f+j*v))%1 for s in (-1,1) for j in range(-K,K+1)}
    def dist(x, y):
        return min((x-y)%1,(y-x)%1)
    def gap(d):
        return min(dist(x,y) for i,x in d.items() for j,y in d.items() if i!=j)
    f = Q(7,40)
    # f-5*nu=0 and the two opposite labels coincide.
    center=Q(7,200)
    check(gap(lines(f,center))==0, "exact alias")
    g=gap(lines(f,center+Q(1,T)))
    check(0<g<=Q(10,T), "near alias")
    truth=lines(f,Q(1601,50000))
    other=lines(f,Q(1601,50000)*Q(6,5))
    check(min(gap(truth),gap(other))>Q(4*Lceil,T),"internal separation")
    check(other[1,5]==truth[1,6],"cross match")
    check(dist(other[1,1],truth[1,1])>Q(6,1000),"first line resolves match")
    print("Exact and near aliases, separated templates and cross match passed.")


def rate_checks(a,b):
    # Bounds for J_0 / sqrt(1-J_0^2), and the two auxiliary amplitudes.
    q=Q
    check(a*a > q('1.18')**2*(1-a*a), "ratio lower")
    check(b*b < q('1.20')**2*(1-b*b), "ratio upper")
    check(q('3.19')**2*(1-b*b)>4, "boosted amplitude")
    check(2*q('3.2')*q('0.006') < q('2.05')-q('2.005'), "protected margin")
    check(2*q('2.4')/3+2*q('3.2')*q('0.006')<2, "side leakage")
    for c in [q(0),q(1),q('1.025')]:
        d=max(1-c,q(0))
        check(1-c/q('1.18') > q('0.13')+q('0.84')*d, "protected endpoints")
    check(q('0.13')**2>q('0.025')**2 and q('0.13')*q('0.84')>q('0.025'),
          "protected quadratic coefficients")
    print("Carrier boost, separation and protected cost margins passed.")
    # Independent finite examples of both optimizing moment regimes.
    for u in [q(1,50),q(1,3),q(4,5),q(9,10),q(99,100)]:
        c=u*q('1.19')
        r,s=max(1,1/c),1/u
        check(1<=r<=s, "order")
        value=-2+q(1,r)+1/s+(r-1)*c*c+(s-1)*u*u
        check(value==-(max(1-c,q(0))**2+(1-u)**2),"moment formula")
    print("Nested moments in both regimes passed.")


def main():
    rho = sum(marginal(y)*score(y)**2 for y in alphabet)
    check(rho == Q(345888, 6900025), "information scale")
    lo, hi = (hidden_sum(h) for h in (-Q(1, 2), Q(1, 2)))
    for h, law in ((-Q(1, 2), lo), (Q(1, 2), hi)):
        check(sum(law.values()) == 1 and min(law.values()) > 0, "probabilities")
        mean = Q(0)
        for (y, z), w in law.items():
            a = score(y)*score(z)
            check(w == marginal(y)*marginal(z)*(1+h*a), "factorization")
            mean += w*a/rho
        check(mean == h*rho, "detector mean")
    tv = sum(abs(hi[v]-lo[v]) for v in hi)/2
    check(tv == Q(4608, 10**6), "proposal baseline")
    print("64 error patterns, 16 outcomes. TV =", tv)
    print("rho =", rho, "I =", rho**2)
    null=hidden_sum(0)
    ds={v:hi[v]-lo[v] for v in null}
    check(sum(ds.values())==0 and sum(ds[v]**2/null[v] for v in null)==rho**2,
          "observed Fisher information")
    for k in range(2):
        for y in alphabet:
            check(sum(d for v,d in ds.items() if v[k]==y)==0, "fixed marginal")
    print("Direct likelihood derivative and both fixed marginals passed.")

    # The first omitted term controls each alternating Bessel series.
    a, b = bessel(0, 9), bessel(0, 10)
    check(Q(765, 1000) < a < b < Q(766, 1000), "carrier")
    check(Q(440, 1000) < bessel(1, 9) < bessel(1, 10) < Q(441, 1000), "sideband")
    check(2*Q(1, 2**4*factorial(4))*Q(10, 9) < Q(6, 1000), "tail")
    check(1-a*a < Q(644, 1000)**2, "noise constant")
    # Use only pi > 3 in these conservative scan bounds.
    tail=Q(6,1000)
    check(max(2*b/3,Q(644,1000))+2*tail < Q(7,10) < a-2*tail, "carrier margin")
    check(2*bessel(1,10)/3+2*tail < bessel(1,9)-2*tail, "final margin")
    low, high = Q("61.972255707748"), Q("61.972255707749")
    check(low**2*rho**2*(1-a*a) < 4 < high**2*rho**2*(1-b*b), "threshold")
    print("61.972255707748 < kappa_star < 61.972255707749")

    # Separate the first four lines from the scan bands by rational intervals.
    f, g, u, v = Q(16, 100), Q(19, 100), Q(31, 1000), Q(43, 1000)
    for k in range(-3, 4):
        x, y = sorted((k*u, k*v))
        check(0 < f+x <= g+y < Q(1, 2), "negative image")
        if k != 0:
            check(f+x > g or g+y < f, "carrier")
        if k != 1:
            check(x > v or y < u, "first sideband")
    print("Band separation and Bessel bounds passed.")
    line_checks()
    rate_checks(a,b)


if __name__ == "__main__":
    main()
