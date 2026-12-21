#pragma once
#include <type_traits>
#include "box.h"
// x=cos(theta). The normalized weight is 2 sin^2(theta) dtheta / pi.
struct Panel {
    I x, m, y, v;
}; // domain, mass, centroid, central second moment
vector<Panel> mesh(int n, bool massonly = false) {
    assert(n >= 4 && (n & (n - 1)) == 0);
    I pi(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
    vector<I> c(n + 1);
    c[0] = 1;
    c[n / 2] = 0;
    c[n] = -1;
    for (int s = n / 4; s >= 1; s /= 2)
        for (int j = s; j < n / 2; j += 2 * s)
            c[n - j] = -(c[j] = sqrt((1 + c[2 * j]) * I(0.5)));
    vector<Panel> out;
    for (int i = 0; i < n; i++) {
        I a = c[i], b = c[i + 1], u = c[std::abs(n / 2 - i)], v = c[std::abs(n / 2 - i - 1)];
        I m = inv(I(n)) + (u * a - v * b) / pi;
        assert(m.l > 0);
        if (massonly) {
            out.push_back({I(b.l, a.h), m, 0, 0});
            continue;
        }
        I m1 = 2 * (v * v * v - u * u * u) / (3 * pi);
        I m2 = inv(I(4 * n)) + (u * a * (a * a - u * u) - v * b * (b * b - v * v)) / (4 * pi);
        I y = m1 / m, e = m2 - m1 * y;
        assert(m.l > 0 && e.l > 0 && y.l > b.h && y.h < a.l);
        out.push_back({I(b.l, a.h), m, y, e});
    }
    return out;
}
// Secant coefficients of the baseline cost, in the notation of the proof.
// T is either an interval, a value with gradient, or a second-order Taylor jet.
template <class T> struct Base {
    T k, l, h, t, d, p, m, c, kd;
    Base(T K, T L, T H) : k(K), l(L), h(H) {
        t = (h - l) / 2;
        d = inv(1 - k * k);
        kd = k * d;
        p = (1 - k) / ((1 - l) * (1 - h));
        m = (1 + k) / ((1 + l) * (1 + h));
        c = kd / (l * h);
    }
    T G(T q) const { return p / (1 - q) + m / (1 + q) - c / q; }
    T B(T q) const { return kd / q + 2 * k * q / (1 - q * q) + q * (p - m + c); }
    T point(I x) const {
        if constexpr (std::is_same_v<T, I>) {
            auto at = [&](I y) { return (l * (1 - y) + h * (1 + y)) / 2; };
            return I(at(x.l).l, at(x.h).h);
        } else
            return (l * T(1 - x) + h * T(1 + x)) / 2;
    }
    T val(I x) const {
        T q = point(x), g = G(q), j = 2 * B(q) - t * t * T(nn(1 - x * x)) * g;
        return sqrt(g * j / d) / (1 - q * q);
    }
};
struct Range : Base<I> {
    using Base<I>::Base;
    // At fixed l,h,k, the derivative is with respect to q.
    J2 curve(I x) const {
        J2 q(point(x), 1), w = inv(1 - q * q);
        J2 g = J2(p) / (1 - q) + J2(m) / (1 + q) - J2(c) / q;
        J2 b = J2(kd) / q + J2(2 * k) * q * w + q * J2(p - m + c);
        J2 product = (q - J2(l)) * (J2(h) - q);
        product.v = sq(t) * nn(1 - x * x);
        J2 j = 2 * b - product * g;
        if (g.v.l <= 0 || j.v.l <= 0)
            return J2(0, 0, 0);
        return sqrt(g * j / J2(d)) * w;
    }
};
