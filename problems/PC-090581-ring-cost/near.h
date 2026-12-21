#pragma once
#include "core.h"
// m=k+v*t, l=m-t, h=m+t. Uniform Taylor estimate in a small corner.
inline bool near(I k, I t, I v, const vector<Panel> &U, bool verbose = false) {
    J2 K(k), T(I(0, t.h), I(1)), V(v);
    Base<J2> s(K, K + T * (V - 1), K + T * (V + 1));
    if (s.G(s.l).v.l <= 0)
        return false;
    // First derivative at zero is v times the derivative along l=h=k+t
    // with k held constant, by oddness of the terms linear in x.
    J2 a(k, 1);
    Base<J2> b(K, a, a);
    if (b.G(K).v.l <= 0)
        return false;
    I A = 2 * b.G(K).v;
    I B = b.val(0).a - 2 * (1 - sq(v)) * b.G(K).a;
    I C = -2 * (1 - sq(v)) * s.G(K).b;
    for (auto p : U)
        C = C + s.val(p.x).b * p.m;
    if (verbose)
        printf("A=%.5f B=%.5f C=%.5f margin=%.5f\n", A.l, B.mag(), C.l, (C - sq(B) / (4 * A)).l);
    return (4 * A * C - sq(B)).l > 0;
}
