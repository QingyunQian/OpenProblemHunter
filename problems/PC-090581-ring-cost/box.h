#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <cstdint>
#include <vector>
using std::array;
using std::max;
using std::min;
using std::vector;
#ifdef NDEBUG
#error assertions required
#endif
#ifdef __FAST_MATH__
#error fast math is not supported
#endif
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
inline double up(double x) {
    assert(std::isfinite(x));
#ifdef LIB_NEXT
    return std::nextafter(x, std::numeric_limits<double>::infinity());
#else
    if (x == 0)
        return std::numeric_limits<double>::denorm_min();
    uint64_t n = std::bit_cast<uint64_t>(x);
    return std::bit_cast<double>(x > 0 ? n + 1 : n - 1);
#endif
}
inline double dn(double x) { return -up(-x); }
struct I {
    double l, h;
    I(double a = 0) : l(a), h(a) {}
    I(double a, double b) : l(a), h(b) { assert(a <= b); }
    double mag() const { return max(-l, h); }
    double mid() const { return (h + l) * 0.5; }
    double wid() const { return h - l; }
};
I operator-(I a) { return {-a.h, -a.l}; }
I operator+(I a, I b) { return {dn(a.l + b.l), up(a.h + b.h)}; }
I operator-(I a, I b) { return a + (-b); }
I operator*(I a, I b) {
    double p = a.l * b.l, q = a.h * b.l, r = a.l * b.h, s = a.h * b.h;
    return {dn(min(min(p, q), min(r, s))), up(max(max(p, q), max(r, s)))};
}
I inv(I a) {
    assert(a.l > 0);
    return {dn(1 / a.h), up(1 / a.l)};
}
I operator/(I a, I b) { return a * inv(b); }
I sqrt(I a) {
    assert(a.l >= 0);
    return {max(0., dn(std::sqrt(a.l))), up(std::sqrt(a.h))};
}
I sq(I a) { return a * a; }
I nn(I a) { return {max(0., a.l), max(0., a.h)}; }
// Value and first partial derivatives in the three box coordinates.
struct D {
    I v;
    array<I, 3> g;
    D(I x = 0) : v(x), g{} {}
    D(int x) : D(I(x)) {}
    D(I x, int j) : D(x) { g[j] = 1; }
};
D operator+(D a, D b) {
    D y(a.v + b.v);
    for (int i = 0; i < 3; i++)
        y.g[i] = a.g[i] + b.g[i];
    return y;
}
D operator-(D a) {
    D y(-a.v);
    for (int i = 0; i < 3; i++)
        y.g[i] = -a.g[i];
    return y;
}
D operator-(D a, D b) { return a + (-b); }
D operator*(D a, D b) {
    D y(a.v * b.v);
    for (int i = 0; i < 3; i++)
        y.g[i] = a.v * b.g[i] + a.g[i] * b.v;
    return y;
}
D inv(D a) {
    D y(inv(a.v));
    I v = -sq(y.v);
    for (int i = 0; i < 3; i++)
        y.g[i] = v * a.g[i];
    return y;
}
D operator/(D a, D b) { return a * inv(b); }
D sqrt(D a) {
    D y(sqrt(a.v));
    I v = inv(2 * y.v);
    for (int i = 0; i < 3; i++)
        y.g[i] = v * a.g[i];
    return y;
}
D sq(D a) { return a * a; }
// Truncated Taylor series v+a*s+b*s^2 (b is half the second derivative).
struct J2 {
    I v, a, b;
    J2(I x = 0, I y = 0, I z = 0) : v(x), a(y), b(z) {}
    J2(int x) : J2(I(x)) {}
};
J2 operator+(J2 x, J2 y) { return {x.v + y.v, x.a + y.a, x.b + y.b}; }
J2 operator-(J2 x) { return {-x.v, -x.a, -x.b}; }
J2 operator-(J2 x, J2 y) { return x + (-y); }
J2 operator*(J2 x, J2 y) {
    return {x.v * y.v, x.a * y.v + x.v * y.a, x.v * y.b + x.a * y.a + x.b * y.v};
}
J2 inv(J2 x) {
    I r = inv(x.v);
    return {r, -x.a * sq(r), sq(r) * (sq(x.a) * r - x.b)};
}
J2 operator/(J2 x, J2 y) { return x * inv(y); }
J2 sqrt(J2 x) {
    I r = sqrt(x.v), v = inv(2 * r), z = x.a * v;
    return {r, z, (x.b - sq(z)) * v};
}
J2 sq(J2 a) { return a * a; }
