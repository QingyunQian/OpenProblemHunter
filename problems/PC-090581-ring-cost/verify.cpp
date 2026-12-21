#include "far.h"
#include <cfenv>
#include "near.h"
using Q = array<I, 3>;
struct Box {
    bool local;
    Q r;
};
template <class T> struct Params {
    T k, l, h, t, v;
    Base<T> model() const { return Base<T>(k, l, h); }
    Params(bool local, T a, T b, T c) : k(a) {
        if (local) {
            t = b;
            v = c;
            l = k + t * (v - 1);
            h = k + t * (v + 1);
        } else {
            l = b;
            h = c;
            t = (h - l) / 2;
            v = (h + l - 2 * k) / (h - l);
        }
    }
    T rhs(const Base<T> &z) const { return 2 * (1 - v * v) * z.G(k); }
};
const double K = sqrt(I(0.5)).h;
const auto small = mesh(8), medium = mesh(16), large = mesh(32), huge = mesh(64);
const auto u128 = mesh(128, true), u512 = mesh(512, true);
long long nodes = 0, leaves = 0, panels = 0;
int maxdepth = 0;
bool direct(const Box &box, Q &priority, const vector<Panel> &mesh) {
    auto [a, b, c] = box.r;
    Params<I> r(box.local, a, b, c);
    Params<I> ctr(box.local, a.mid(), b.mid(), c.mid());
    Params<D> e(box.local, D(a, 0), D(b, 1), D(c, 2));
    Range z(r.k, r.l, r.h);
    auto z0 = ctr.model();
    auto dz = e.model();
    D delta = -e.rhs(dz);
    // Two bounds: direct interval evaluation, and a centred form of the
    // sum of smooth centroid terms minus the right hand side. Panel
    // remainders and whole-panel range bounds are kept outside this sum.
    I value = -ctr.rhs(z0);
    I naive = -r.rhs(z);

    Q dx;
    for (int i = 0; i < 3; i++)
        dx[i] = box.r[i] - box.r[i].mid();
    for (auto &u : mesh) {
        ++panels;
        auto y = z.curve(u.x);
        I add;
        if (y.v.l > 0 && (u.v * y.b * sq(r.t)).l >= -0.02 * u.m.h * y.v.l) {
            add = u.v * y.b * sq(r.t);
            naive = naive + u.m * z.val(u.y) + add;
            value = value + u.m * z0.val(u.y) + add;
            delta = delta + D(u.m) * dz.val(u.y);
        } else {
            // Possible zero or costly curvature bound. Use the range of J directly.
            I q = z.point(u.x), g = z.G(q), j = 2 * z.B(q) - sq(z.t) * nn(1 - sq(u.x)) * g;
            add = u.m * sqrt(nn(nn(g) * nn(j) / z.d)) / (1 - q * q);
            naive = naive + add;
            value = value + add;
        }
    }
    for (int i = 0; i < 3; i++) {
        priority[i] = dx[i] * delta.g[i];
        value = value + priority[i];
    }
    return naive.l > 0 || value.l > 0;
}
void search(Box box, int depth = 0) {
    for (I u : box.r)
        assert(u.l <= u.h);
    assert(depth <= 120);
    maxdepth = max(depth, maxdepth);
    ++nodes;
    auto &[a, b, c] = box.r;
    bool sm = box.local;
    if (!sm) {
        a.l = max(a.l, b.l);
        a.h = min(a.h, c.h);
        if (a.l > a.h || (c - b).h < 0.125)
            return;
        b.h = min(b.h, a.h);
        c.l = max(c.l, a.l);
        if ((c - b).l < 0.0625) {
            b.h = min(b.h, up(c.h - 0.125));
            c.l = max(c.l, dn(b.l + 0.125));
            if ((c - b).l < 0.0625) {
                int j = b.wid() >= c.wid() ? 1 : 2;
                auto left = box;
                left.r[j].h = box.r[j].l = box.r[j].mid();
                search(left, depth + 1);
                search(box, depth + 1);
                return;
            }
        }
    }
    Params<I> r(sm, a, b, c);
    if (sm && a.l >= K - 0x1p-16 && b.h <= 0x1p-16 && c.mag() <= 0x1p-12)
        return;
    if ((2 * r.k * r.h * (1 + r.k * r.h) + sq(r.h)).h < 1)
        return;
    if (r.l.h <= 0 || r.h.l >= 1)
        return;
    Q priority{};
    bool regular = r.l.l > 0 && r.h.h < 1;
    if (regular) {
        Range z(r.k, r.l, r.h);
        if (z.G(r.l).h < 0)
            return;
        if (sm && a.l >= .375 && z.G(r.k).h <= 1. / 4096)
            return;
        if ((I(600) * (1 - sq(r.h)) - (1 - sq(r.l))).h < 0)
            return;
        if (!sm && c.l >= .979) {
            Far f(r.k, r.l, r.h);
            if (f.far(u128) || (depth >= 14 && f.far(u512))) {
                ++leaves;
                return;
            }
            priority = {I(a.wid() * 5), I(b.wid() * 2), I(c.wid() / (1 - c.l))};
        } else {
            if (direct(box, priority, small)) {
                ++leaves;
                return;
            }
            if (depth > 10 && direct(box, priority, medium)) {
                ++leaves;
                return;
            }
            if (depth > 15 && direct(box, priority, large)) {
                ++leaves;
                return;
            }
            if (depth > 25 && direct(box, priority, huge)) {
                ++leaves;
                return;
            }
        }
    }
    if (depth > 118 || nodes > 20000000) {
        fprintf(stderr, "stuck %d %d %.16g %.16g %.16g %.16g %.16g %.16g\n", sm, depth, a.l, a.h,
                b.l, b.h, c.l, c.h);
        std::exit(2);
    }
    // Branch choice is a heuristic. Both closed children are checked.
    if (sm && a.h < 0.59 && regular)
        priority = {I(a.wid()), I(b.wid()), I(c.wid() * b.h)};
    int j = -1;
    double score = -1;
    for (int i = 0; i < 3; i++) {
        double w = box.r[i].wid();
        if (w < 1.e-15)
            continue;
        double s = regular ? priority[i].mag() : w;
        if (s > score) {
            score = s;
            j = i;
        }
    }
    assert(j >= 0);
    auto left = box;
    left.r[j].h = box.r[j].l = box.r[j].mid();
    search(left, depth + 1);
    search(box, depth + 1);
}
void check(bool local, I a, I b, I c) {
    assert(a.l >= 0.125 && a.h <= K);
    long long start = nodes;
    search({local, {a, b, c}});
    printf("%s k=[%.15g, %.15g] last=[%.15g, %.15g] nodes=%lld\n", local ? "short" : "long", a.l,
           a.h, c.l, c.h, nodes - start);
    fflush(stdout);
}
int main() {
    assert(std::fegetround() == FE_TONEAREST);
    assert(std::bit_cast<uint64_t>(1.) == 0x3ff0000000000000ULL);
    assert(dn(0.) < 0 && up(0.) > 0 && dn(-1.) < -1. && up(-1.) > -1.);
    // This single estimate covers all uses of the small corner in search().
    assert(near({dn(K - 0x1p-16), K}, {0, 0x1p-16}, {-0x1p-12, 0x1p-12}, mesh(8192, true), true));
#ifdef OTHER_CUTS
    const vector<double> cuts = {.125, .484375, .5625, .65625, .69921875, K};
    const vector<double> split = {.125, .875, .98046875, 1. - 1. / 4096};
#else
    const vector<double> cuts = {.125, .5, .59375, .671875, .703125, K};
    const vector<double> split = {.125, .90625, .98046875, 1. - 1. / 4096};
#endif
    for (unsigned i = 1; i < cuts.size(); ++i) {
        I a(cuts[i - 1], cuts[i]);
        check(true, a, {0., .0625}, {-1., 1.});
        for (unsigned j = 1; j < split.size(); ++j)
            check(false, a, {1. / 256, K}, {split[j - 1], split[j]});
    }
    printf("PASS nodes=%lld quadrature_or_sum=%lld central_panels=%lld max_depth=%d\n", nodes,
           leaves, panels, maxdepth);
}
