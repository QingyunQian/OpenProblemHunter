#pragma once
#include "core.h"
// Divide the scalar inequality by p. Evaluate the conjugate factor as
// B(q)+B(l)+H(q)-H(l) to avoid cancellation near h=1.
struct Far : Range {
    using Range::Range;
    bool far(const vector<Panel> &U) const {
        I P = (1 - l) * (1 - h) / (1 - k), M = m * P, C = c * P;
        I K = k * P;
        I R = 1 + C - M;
        I scale = I(1) - sq((h + l - 2 * k) / (h - l));
        scale.h = min(1., scale.h);
        if (h.l > k.h && k.l > l.h)
            scale.h = min(scale.h, (4 * (k - l) / (h - l) * ((h - k) / (h - l))).h);
        I Y = 2 * scale * (inv(1 - k) + M / (1 + k) - C / k);
        I L = K * d / l + 2 * K * l / (1 - l * l) + l * R;
        I val = 0;
        for (auto u : U) {
            I q = point(u.x);
            I g = inv(1 - q) + M / (1 + q) - C / q;
            I B = K * d / q + 2 * K * q / (1 - q * q) + q * R;
            I extra = P * nn(2 * (q - l) * (q + l)) / ((1 - q * q) * (1 - l * l));
            I j = B + L + extra;
            val = val + u.m * sqrt(nn(nn(g) * nn(j) / d)) / (1 - q * q);
        }
        return val.l > Y.h;
    }
};
