// Exact 2-adic quotient-lifting exclusion for d = 20 -> |B| = 24.
// Covers BOTH abelian domains A in {C20, C2 x C10} and BOTH remaining targets
// B in {C24 (H = C8), C2 x C12 (H = C4 x C2)}; the third target C2^2 x C6 is
// excluded analytically by |B[2]| = 8 > 4 = 24 - 20.
// Compile: g++ -O3 -std=c++17 [-fopenmp] excl_20_24_quot.cpp -o excl_20_24_quot

#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;

struct GroupA {
    string name;
    int add[20][20], neg[20];
    vector<int> invs;
    vector<int> canon;
    vector<array<int, 20>> autos;
    uint32_t shift_lo[20][1024], shift_hi[20][1024];

    void init(bool cyclic) {
        if (cyclic) {
            name = "C20";
            for (int i = 0; i < 20; i++) {
                neg[i] = (20 - i) % 20;
                for (int j = 0; j < 20; j++) add[i][j] = (i + j) % 20;
            }
            for (int u = 1; u < 20; u++) {
                if (gcd(u, 20) == 1) {
                    array<int, 20> p;
                    for (int x = 0; x < 20; x++) p[x] = (u * x) % 20;
                    autos.push_back(p);
                }
            }
        } else {
            name = "C2xC10";
            auto idx = [](int a, int b) { return a * 10 + b; };
            for (int a1 = 0; a1 < 2; a1++) for (int b1 = 0; b1 < 10; b1++) {
                int i = idx(a1, b1);
                neg[i] = idx(a1, (10 - b1) % 10);
                for (int a2 = 0; a2 < 2; a2++) for (int b2 = 0; b2 < 10; b2++)
                    add[i][idx(a2, b2)] = idx((a1 + a2) % 2, (b1 + b2) % 10);
            }
            for (int m00 = 0; m00 < 2; m00++) for (int m01 = 0; m01 < 2; m01++)
            for (int m10 = 0; m10 < 2; m10++) for (int m11 = 0; m11 < 2; m11++) {
                if ((m00 * m11 - m01 * m10) % 2 == 0) continue;
                for (int u5 = 1; u5 < 5; u5++) {
                    array<int, 20> p;
                    for (int a = 0; a < 2; a++) for (int b = 0; b < 10; b++) {
                        int nb0 = (m00 * a + m01 * (b % 2)) % 2;
                        int nb1 = (m10 * a + m11 * (b % 2)) % 2;
                        int nr5 = (u5 * (b % 5)) % 5;
                        int ny = (5 * nb1 + 6 * nr5) % 10;
                        p[idx(a, b)] = idx(nb0, ny);
                    }
                    autos.push_back(p);
                }
            }
        }
        vector<int> vis(20, 0);
        for (int a = 1; a < 20; a++) {
            if (add[a][a] == 0) invs.push_back(a);
            if (!vis[a]) {
                canon.push_back(a);
                vis[a] = vis[neg[a]] = 1;
            }
        }
        for (size_t si = 0; si < canon.size(); si++) {
            int a = canon[si];
            for (int m = 0; m < 1024; m++) {
                uint32_t r0 = 0, r1 = 0;
                for (int y = 0; y < 10; y++) if ((m >> y) & 1) r0 |= 1u << add[y][neg[a]];
                for (int y = 0; y < 10; y++) if ((m >> y) & 1) r1 |= 1u << add[y + 10][neg[a]];
                shift_lo[si][m] = r0;
                shift_hi[si][m] = r1;
            }
        }
    }

    inline uint32_t shift(int si, uint32_t X) const {
        return shift_lo[si][X & 1023] | shift_hi[si][X >> 10];
    }
    inline bool is_inv(int a) const { return add[a][a] == 0; }

    uint32_t canonicalize(uint32_t X) const {
        int w = __builtin_popcount(X);
        uint32_t best = 0xFFFFFFFFu;
        uint32_t Xs[2] = {X, ((1u << 20) - 1u) ^ X};
        int cntX = (w == 10) ? 2 : 1;
        for (int xi = 0; xi < cntX; xi++) {
            uint32_t X0 = Xs[xi];
            for (int b = 0; b < 20; b++) {
                if (!((X0 >> b) & 1u)) continue;
                uint32_t Xt = 0;
                int nb = neg[b];
                for (int x = 0; x < 20; x++) if ((X0 >> x) & 1u) Xt |= 1u << add[x][nb];
                for (const auto& perm : autos) {
                    uint32_t Xp = 0;
                    for (int x = 0; x < 20; x++) if ((Xt >> x) & 1u) Xp |= 1u << perm[x];
                    if (Xp < best) best = Xp;
                }
            }
        }
        return best;
    }
};

long long lift8(const GroupA& A, uint32_t X, uint32_t Y, int kind) {
    int lo[20];
    for (int x = 0; x < 20; x++) lo[x] = ((X >> x) & 1) + 2 * ((Y >> x) & 1);

    struct Test { int si; uint32_t mask, carry; int n; bool is_inv; int b; };
    vector<Test> tests;
    uint32_t sys_c[20] = {0};
    int sys_r[20] = {0};
    bool has_piv[20] = {false};

    auto add_eq = [&](uint32_t coeff, int rhs) -> bool {
        coeff &= ~1u;
        while (coeff) {
            int j = 31 - __builtin_clz(coeff);
            if (!has_piv[j]) {
                has_piv[j] = true; sys_c[j] = coeff; sys_r[j] = rhs;
                return true;
            }
            coeff ^= sys_c[j]; rhs ^= sys_r[j];
        }
        return (rhs == 0);
    };

    for (size_t si = 0; si < A.canon.size(); si++) {
        int a = A.canon[si];
        bool inv = A.is_inv(a);
        for (int b = 0; b < 4; b++) {
            uint32_t mask = 0, carry = 0;
            int cnt = 0;
            for (int x = 0; x < 20; x++) {
                int y = A.add[x][a];
                if (((lo[y] - lo[x] + 4) & 3) == b) {
                    mask |= 1u << x;
                    if (kind == 8 && lo[y] < lo[x]) carry |= 1u << x;
                    cnt++;
                }
            }
            if (cnt > 6) return 0;
            if (inv && b == 0 && cnt > 4) return 0;
            if (inv && kind == 4 && b == 2 && cnt > 4) return 0;
            if (cnt > 0) tests.push_back({(int)si, mask, carry, cnt, inv, b});

            if (cnt == 6) {
                uint32_t coeff = 0;
                for (int x = 0; x < 20; x++) if ((mask >> x) & 1u) coeff ^= (1u << x) ^ (1u << A.add[x][a]);
                if (!add_eq(coeff, 1 ^ (__builtin_popcount(carry) & 1))) return 0;
            }
            if (inv && (b == 0 || b == 2)) {
                uint32_t coeff = 0;
                for (int x = 0; x < 20; x++) if ((mask >> x) & 1u) coeff ^= (1u << x) ^ (1u << A.add[x][a]);
                int target_parity = (kind == 8 && b == 2) ? ((cnt / 2) & 1) : 0;
                if (!add_eq(coeff, target_parity ^ (__builtin_popcount(carry) & 1))) return 0;
            }
        }
    }

    vector<int> free_bits, pivs;
    for (int j = 1; j < 20; j++) {
        if (!has_piv[j]) free_bits.push_back(j);
        else pivs.push_back(j);
    }
    int nf = (int)free_bits.size();
    long long surv = 0;
    uint64_t lim = 1ULL << nf;
    for (uint64_t m = 0; m < lim; m++) {
        uint32_t Z = 0;
        for (int k = 0; k < nf; k++) if ((m >> k) & 1ULL) Z |= 1u << free_bits[k];
        for (int j : pivs) if ((__builtin_popcount(sys_c[j] & Z) ^ sys_r[j]) & 1) Z |= 1u << j;
        bool ok = true;
        for (const auto& t : tests) {
            uint32_t sZ = A.shift(t.si, Z);
            int c1 = __builtin_popcount(((Z ^ sZ) ^ t.carry) & t.mask);
            int c0 = t.n - c1;
            if (c0 > 3 || c1 > 3) { ok = false; break; }
            if (t.is_inv) {
                if (kind == 8) {
                    if (t.b == 0 && (c0 > 2 || c1 > 2 || (c0 & 1) || (c1 & 1))) { ok = false; break; }
                    if (t.b == 2 && c0 != c1) { ok = false; break; }
                } else {
                    if ((t.b == 0 || t.b == 2) && (c0 > 2 || c1 > 2 || (c0 & 1) || (c1 & 1))) { ok = false; break; }
                }
            }
        }
        if (ok) surv++;
    }
    return surv;
}

void run_case(bool cyclic) {
    GroupA A;
    A.init(cyclic);

    set<uint32_t> reps_c24, reps_c2c12;
    for (uint32_t X = 1; X < (1u << 20); X += 2) {
        int w = __builtin_popcount(X);
        if (w < 6 || w > 10) continue;
        bool ok24 = true, ok12 = true;
        for (size_t si = 0; si < A.canon.size(); si++) {
            int a = A.canon[si];
            uint32_t sX = A.shift(si, X);
            int bc = __builtin_popcount(X ^ sX);
            if (A.is_inv(a)) {
                if (bc != 10 && bc != 12) { ok24 = ok12 = false; break; }
                if (bc != 12) ok12 = false;
            } else {
                if (bc < 8 || bc > 12 || (bc & 1)) { ok24 = ok12 = false; break; }
            }
        }
        if (!ok24) continue;
        uint32_t rep = A.canonicalize(X);
        reps_c24.insert(rep);
        if (ok12) reps_c2c12.insert(rep);
    }

    auto process = [&](const set<uint32_t>& reps_set, int kind, const string& label) {
        vector<uint32_t> reps(reps_set.begin(), reps_set.end());
        long long total_c4 = 0, total_h8 = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_c4, total_h8)
        #endif
        for (size_t ri = 0; ri < reps.size(); ri++) {
            uint32_t X = reps[ri];
            int j = __builtin_ctz(~X);
            struct Check { int si; uint32_t z, borrow; int zc; bool inv; };
            vector<Check> checks;
            for (size_t si = 0; si < A.canon.size(); si++) {
                int a = A.canon[si];
                uint32_t sX = A.shift(si, X);
                uint32_t z = X ^ sX;
                checks.push_back({(int)si, z, X & z, __builtin_popcount(z), A.is_inv(a)});
            }
            sort(checks.begin(), checks.end(), [](const Check& u, const Check& v) {
                if (u.inv != v.inv) return u.inv > v.inv;
                return u.zc > v.zc;
            });
            uint32_t step = 1u << (j + 1);
            for (uint32_t lower = 0; lower < (1u << j); lower += 2) {
                for (uint32_t Y = lower; Y < (1u << 20); Y += step) {
                    bool ok = true;
                    for (const auto& ch : checks) {
                        uint32_t sY = A.shift(ch.si, Y);
                        uint32_t w = (Y ^ sY) ^ ch.borrow;
                        int c3 = __builtin_popcount(ch.z & w);
                        int c1 = ch.zc - c3;
                        if (c3 > 6 || c1 > 6) { ok = false; break; }
                        if (ch.inv && c3 != c1) { ok = false; break; }
                        int c2 = __builtin_popcount(w) - c3;
                        int c0 = (20 - ch.zc) - c2;
                        if (c0 > 6 || c2 > 6) { ok = false; break; }
                        if (ch.inv) {
                            if (c0 > 4 || (c0 & 1) || (c2 & 1)) { ok = false; break; }
                            if (kind == 4 && c2 > 4) { ok = false; break; }
                        }
                    }
                    if (ok) {
                        total_c4++;
                        total_h8 += lift8(A, X, Y, kind);
                    }
                }
            }
        }
        cout << "EXCLUDE d=20 A=" << A.name << " " << label
             << " | bin=" << reps.size()
             << " c4=" << total_c4
             << " h8=" << total_h8 << "\n" << flush;
    };

    process(reps_c2c12, 4, "B=C2xC12");
    process(reps_c24, 8, "B=C24");
}

int main() {
    run_case(false);
    run_case(true);
    return 0;
}
