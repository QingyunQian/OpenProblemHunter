// Exact 5-block exhaustive solver for d = 20 (both A = C20 = C5 x C4 and
// A = C2 x C10 = C5 x C2^2) into any finite abelian target B of order N <= 63.
// Compile: g++ -O3 -std=c++17 [-fopenmp] excl_20_blocks.cpp -o excl_20_blocks
// Usage:
//   ./excl_20_blocks --pos-ctrl             (live positive control on C20->C31 & C2xC10->C37)
//   ./excl_20_blocks cyc|nc B_facs [max_sh] (e.g. cyc 23, nc 5,5, cyc 3,9, nc 3,3,3, cyc 27)

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <climits>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;

struct GroupB {
    vector<int> facs;
    int N = 0;
    vector<vector<int>> elems;
    int add[64][64], sub[64][64], neg[64];
    int pbit[64][64];
    int npairs = 0;
    vector<array<int, 64>> autos;

    void init(const vector<int>& f) {
        facs = f; N = 1;
        for (int m : facs) N *= m;
        assert(N >= 2 && N <= 63);
        elems.resize(N);
        for (int i = 0; i < N; i++) {
            int x = i; elems[i].resize(facs.size());
            for (int k = (int)facs.size() - 1; k >= 0; k--) { elems[i][k] = x % facs[k]; x /= facs[k]; }
        }
        auto idx = [&](const vector<int>& v) {
            int r = 0; for (size_t k = 0; k < facs.size(); k++) r = r * facs[k] + v[k]; return r;
        };
        vector<int> tmp(facs.size());
        for (int i = 0; i < N; i++) {
            for (size_t k = 0; k < facs.size(); k++) tmp[k] = (facs[k] - elems[i][k]) % facs[k];
            neg[i] = idx(tmp);
            for (int j = 0; j < N; j++) {
                for (size_t k = 0; k < facs.size(); k++) tmp[k] = (elems[i][k] + elems[j][k]) % facs[k];
                add[i][j] = idx(tmp);
                for (size_t k = 0; k < facs.size(); k++) tmp[k] = (elems[i][k] - elems[j][k] + facs[k]) % facs[k];
                sub[i][j] = idx(tmp);
            }
        }
        vector<int> pid(N, -1);
        npairs = 0;
        for (int b = 0; b < N; b++) {
            if (b == neg[b]) continue;
            if (pid[b] == -1) pid[b] = pid[neg[b]] = npairs++;
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) pbit[i][j] = pid[sub[i][j]];

        autos.clear();
        if (facs.size() == 1) {
            for (int u = 1; u < N; u++) if (gcd(u, N) == 1) {
                array<int, 64> a{};
                for (int x = 0; x < N; x++) a[x] = (u * x) % N;
                autos.push_back(a);
            }
        } else if (facs.size() == 2 && facs[0] == facs[1]) {
            int p = facs[0];
            for (int m00 = 0; m00 < p; m00++) for (int m01 = 0; m01 < p; m01++)
            for (int m10 = 0; m10 < p; m10++) for (int m11 = 0; m11 < p; m11++) {
                int det = (m00 * m11 - m01 * m10) % p; if (det < 0) det += p;
                if (gcd(det, p) != 1) continue;
                array<int, 64> a{};
                for (int x = 0; x < p; x++) for (int y = 0; y < p; y++)
                    a[x * p + y] = ((m00 * x + m01 * y) % p) * p + ((m10 * x + m11 * y) % p);
                autos.push_back(a);
            }
        } else if (facs == vector<int>{3, 9}) {
            for (int a : {1, 2}) for (int b = 0; b < 3; b++)
            for (int c = 0; c < 3; c++) for (int d = 1; d < 9; d++) {
                if (gcd(d, 9) != 1) continue;
                array<int, 64> mp{};
                for (int x = 0; x < 3; x++) for (int y = 0; y < 9; y++)
                    mp[x * 9 + y] = ((a * x + c * y) % 3) * 9 + ((3 * b * x + d * y) % 9);
                autos.push_back(mp);
            }
        } else if (facs == vector<int>{3, 3, 3}) {
            for (int a0 = 0; a0 < 3; a0++) for (int a1 = 0; a1 < 3; a1++) for (int a2 = 0; a2 < 3; a2++) {
                if (a0 == 0 && a1 == 0 && a2 == 0) continue;
                for (int b0 = 0; b0 < 3; b0++) for (int b1 = 0; b1 < 3; b1++) for (int b2 = 0; b2 < 3; b2++) {
                    if ((a0*b1-a1*b0)%3==0 && (a0*b2-a2*b0)%3==0 && (a1*b2-a2*b1)%3==0) continue;
                    for (int c0 = 0; c0 < 3; c0++) for (int c1 = 0; c1 < 3; c1++) for (int c2 = 0; c2 < 3; c2++) {
                        int det = (a0*(b1*c2-b2*c1) - a1*(b0*c2-b2*c0) + a2*(b0*c1-b1*c0)) % 3;
                        if (det == 0) continue;
                        array<int, 64> mp{};
                        for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int z = 0; z < 3; z++)
                            mp[(x*3+y)*3+z] = (((a0*x+b0*y+c0*z)%3)*3 + ((a1*x+b1*y+c1*z)%3))*3 + ((a2*x+b2*y+c2*z)%3);
                        autos.push_back(mp);
                    }
                }
            }
        } else if (facs.size() == 3 && facs[0] == 2 && facs[1] == 2 && facs[2] % 2 == 1) {
            int m = facs[2];
            for (int a0 = 0; a0 < 2; a0++) for (int a1 = 0; a1 < 2; a1++)
            for (int b0 = 0; b0 < 2; b0++) for (int b1 = 0; b1 < 2; b1++) {
                if ((a0 * b1 - a1 * b0) % 2 == 0) continue;
                for (int u = 1; u < m; u++) {
                    if (gcd(u, m) != 1) continue;
                    array<int, 64> mp{};
                    for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) for (int z = 0; z < m; z++)
                        mp[(x*2+y)*m + z] = (((a0*x+b0*y)%2)*2 + ((a1*x+b1*y)%2))*m + ((u*z)%m);
                    autos.push_back(mp);
                }
            }
        } else {
            array<int, 64> id{};
            for (int x = 0; x < N; x++) id[x] = x;
            autos.push_back(id);
        }

        // Runtime verification that autos is a genuine subgroup of Aut(B).
        if (autos.size() <= 500) {
            set<vector<int>> aset;
            for (const auto& au : autos) {
                vector<int> v(au.begin(), au.begin() + N);
                for (int x = 0; x < N; x++) for (int y = 0; y < N; y++)
                    assert(au[add[x][y]] == add[au[x]][au[y]]);
                aset.insert(v);
            }
            for (const auto& a1 : autos) for (const auto& a2 : autos) {
                vector<int> comp(N);
                for (int x = 0; x < N; x++) comp[x] = a1[a2[x]];
                assert(aset.count(comp));
            }
        }
    }
};

GroupB B;
bool is_cyclic_A;
vector<int> canon3_tbl;
uint64_t fwd_tbl[64][8][256], bwd_tbl[64][8][256];
int nbytes;

inline int pack3(int a, int b, int c) { return (a << 12) | (b << 6) | c; }

void init_tables() {
    int N = B.N;
    canon3_tbl.assign(N * N * N, INT_MAX);
    vector<int> min1(N, 999);
    vector<vector<int>> aut1(N);
    for (int d = 0; d < N; d++) {
        for (size_t ai = 0; ai < B.autos.size(); ai++) min1[d] = min(min1[d], B.autos[ai][d]);
        for (size_t ai = 0; ai < B.autos.size(); ai++)
            if (B.autos[ai][d] == min1[d]) aut1[d].push_back((int)ai);
    }
    for (int d1 = 0; d1 < N; d1++) {
        int m1 = min1[d1];
        for (int d2 = 0; d2 < N; d2++) {
            int m2 = 999;
            for (int ai : aut1[d1]) m2 = min(m2, B.autos[ai][d2]);
            vector<int> aut2;
            for (int ai : aut1[d1]) if (B.autos[ai][d2] == m2) aut2.push_back(ai);
            int base = (d1 * N + d2) * N;
            for (int d3 = 0; d3 < N; d3++) {
                int m3 = 999;
                for (int ai : aut2) m3 = min(m3, B.autos[ai][d3]);
                canon3_tbl[base + d3] = pack3(m1, m2, m3);
            }
        }
    }
    nbytes = (N + 7) / 8;
    memset(fwd_tbl, 0, sizeof(fwd_tbl));
    memset(bwd_tbl, 0, sizeof(bwd_tbl));
    for (int fat = 0; fat < N; fat++) {
        for (int byte = 0; byte < nbytes; byte++) {
            for (int m = 0; m < 256; m++) {
                uint64_t fb = 0, bb = 0;
                for (int k = 0; k < 8; k++) {
                    int u = byte * 8 + k;
                    if (u < N && ((m >> k) & 1)) {
                        fb |= 1ULL << B.add[fat][u];
                        bb |= 1ULL << B.sub[fat][u];
                    }
                }
                fwd_tbl[fat][byte][m] = fb;
                bwd_tbl[fat][byte][m] = bb;
            }
        }
    }
}

inline uint64_t map_fwd(int fat, uint64_t used) {
    uint64_t r = fwd_tbl[fat][0][used & 255] | fwd_tbl[fat][1][(used >> 8) & 255]
               | fwd_tbl[fat][2][(used >> 16) & 255] | fwd_tbl[fat][3][(used >> 24) & 255];
    if (nbytes > 4) {
        r |= fwd_tbl[fat][4][(used >> 32) & 255] | fwd_tbl[fat][5][(used >> 40) & 255];
        if (nbytes > 6) r |= fwd_tbl[fat][6][(used >> 48) & 255] | fwd_tbl[fat][7][(used >> 56) & 255];
    }
    return r;
}
inline uint64_t map_bwd(int fat, uint64_t used) {
    uint64_t r = bwd_tbl[fat][0][used & 255] | bwd_tbl[fat][1][(used >> 8) & 255]
               | bwd_tbl[fat][2][(used >> 16) & 255] | bwd_tbl[fat][3][(used >> 24) & 255];
    if (nbytes > 4) {
        r |= bwd_tbl[fat][4][(used >> 32) & 255] | bwd_tbl[fat][5][(used >> 40) & 255];
        if (nbytes > 6) r |= bwd_tbl[fat][6][(used >> 48) & 255] | bwd_tbl[fat][7][(used >> 56) & 255];
    }
    return r;
}

inline int canon_block(const array<int,4>& blk) {
    int N = B.N, best = INT_MAX;
    if (is_cyclic_A) {
        for (int t = 0; t < 4; t++) {
            int x0 = blk[t];
            int d2 = B.sub[blk[(t + 2) & 3]][x0];
            int d1 = B.sub[blk[(t + 1) & 3]][x0];
            int d3 = B.sub[blk[(t + 3) & 3]][x0];
            int cA = canon3_tbl[(d2 * N + d1) * N + d3];
            int cB = canon3_tbl[(d2 * N + d3) * N + d1];
            if (cA < best) best = cA;
            if (cB < best) best = cB;
        }
    } else {
        static const int gl[6][4] = {{0,1,2,3},{0,1,3,2},{0,2,1,3},{0,2,3,1},{0,3,1,2},{0,3,2,1}};
        for (int t = 0; t < 4; t++) {
            int x0 = blk[t];
            for (int g = 0; g < 6; g++) {
                int d1 = B.sub[blk[t ^ gl[g][1]]][x0];
                int d2 = B.sub[blk[t ^ gl[g][2]]][x0];
                int d3 = B.sub[blk[t ^ gl[g][3]]][x0];
                int cur = canon3_tbl[(d1 * N + d2) * N + d3];
                if (cur < best) best = cur;
            }
        }
    }
    return best;
}

bool valid_block_internal(const array<int,4>& x, uint64_t inv_m[3], uint64_t& s1_m) {
    if (is_cyclic_A) {
        int p1 = B.pbit[x[2]][x[0]], p2 = B.pbit[x[3]][x[1]];
        if (p1 < 0 || p2 < 0 || p1 == p2) return false;
        inv_m[0] = (1ULL << p1) | (1ULL << p2);
        s1_m = 0;
        for (int k = 0; k < 4; k++) {
            uint64_t bit = 1ULL << B.sub[x[(k + 1) & 3]][x[k]];
            if (s1_m & bit) return false;
            s1_m |= bit;
        }
        return true;
    } else {
        int p1a = B.pbit[x[1]][x[0]], p1b = B.pbit[x[3]][x[2]];
        if (p1a < 0 || p1b < 0 || p1a == p1b) return false;
        int p2a = B.pbit[x[2]][x[0]], p2b = B.pbit[x[3]][x[1]];
        if (p2a < 0 || p2b < 0 || p2a == p2b) return false;
        int p3a = B.pbit[x[3]][x[0]], p3b = B.pbit[x[2]][x[1]];
        if (p3a < 0 || p3b < 0 || p3a == p3b) return false;
        inv_m[0] = (1ULL << p1a) | (1ULL << p1b);
        inv_m[1] = (1ULL << p2a) | (1ULL << p2b);
        inv_m[2] = (1ULL << p3a) | (1ULL << p3b);
        s1_m = 0;
        return true;
    }
}

struct State {
    int f[20];
    uint64_t inv_m[3];
    uint64_t s1_m;
    uint64_t sh_m[2][4];
};

atomic<bool> found_sol(false);

inline uint64_t inter_allowed(const State& st, int b, int s, uint64_t FULL) {
    uint64_t al = FULL;
    for (int a = 0; a < b; a++) {
        int r = b - a;
        bool fwd = (r <= 2);
        int ri = fwd ? (r - 1) : (4 - r);
        for (int t = 0; t < 4; t++) {
            int m = is_cyclic_A ? (fwd ? ((s - t) & 3) : ((t - s) & 3)) : (s ^ t);
            uint64_t used = st.sh_m[ri][m];
            int fat = st.f[a * 4 + t];
            al &= ~(fwd ? map_fwd(fat, used) : map_bwd(fat, used));
            if (!al) return 0;
        }
    }
    return al;
}

void dfs(int pos, State& st, int thresh, int u1_min, uint64_t& nodes) {
    if (found_sol.load(memory_order_relaxed)) return;
    nodes++;
    if (pos == 20) {
        found_sol.store(true);
        return;
    }
    int b = pos >> 2, s = pos & 3;
    uint64_t FULL = (1ULL << B.N) - 1ULL;

    if (s == 0 && b >= 3) {
        for (int s2 = 1; s2 < 4; s2++) if (!inter_allowed(st, b, s2, FULL)) return;
    }

    uint64_t allowed = FULL;
    if (s == 0 && b >= 2 && u1_min > 0) allowed &= ~((1ULL << u1_min) - 1ULL);

    if (is_cyclic_A) {
        if (s == 1) {
            allowed &= ~map_fwd(st.f[b * 4], st.s1_m);
        } else if (s == 2) {
            allowed &= ~map_fwd(st.f[b * 4 + 1], st.s1_m);
            int x0 = st.f[b * 4];
            uint64_t tmp = allowed;
            while (tmp) {
                int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
                int pb = B.pbit[v][x0];
                if (pb < 0 || ((st.inv_m[0] >> pb) & 1ULL)) allowed ^= 1ULL << v;
            }
        } else if (s == 3) {
            allowed &= ~map_fwd(st.f[b * 4 + 2], st.s1_m);
            allowed &= ~map_bwd(st.f[b * 4], st.s1_m);
            int x0 = st.f[b * 4], x1 = st.f[b * 4 + 1], x2 = st.f[b * 4 + 2];
            uint64_t tmp = allowed;
            while (tmp) {
                int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
                int pb = B.pbit[v][x1];
                if (B.sub[v][x2] == B.sub[x0][v] || pb < 0 || ((st.inv_m[0] >> pb) & 1ULL)) allowed ^= 1ULL << v;
            }
        }
    } else {
        if (s == 1) {
            int x0 = st.f[b * 4];
            uint64_t tmp = allowed;
            while (tmp) {
                int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
                int pb = B.pbit[v][x0];
                if (pb < 0 || ((st.inv_m[0] >> pb) & 1ULL)) allowed ^= 1ULL << v;
            }
        } else if (s == 2) {
            int x0 = st.f[b * 4], x1 = st.f[b * 4 + 1];
            uint64_t tmp = allowed;
            while (tmp) {
                int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
                int pb2 = B.pbit[v][x0], pb3 = B.pbit[v][x1];
                if (pb2 < 0 || pb3 < 0 || ((st.inv_m[1] >> pb2) & 1ULL) || ((st.inv_m[2] >> pb3) & 1ULL)) allowed ^= 1ULL << v;
            }
        } else if (s == 3) {
            int x0 = st.f[b * 4], x1 = st.f[b * 4 + 1], x2 = st.f[b * 4 + 2];
            uint64_t tmp = allowed;
            while (tmp) {
                int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
                int pb1 = B.pbit[v][x2], pb2 = B.pbit[v][x1], pb3 = B.pbit[v][x0];
                if (pb1 < 0 || pb2 < 0 || pb3 < 0 ||
                    ((st.inv_m[0] >> pb1) & 1ULL) || ((st.inv_m[1] >> pb2) & 1ULL) || ((st.inv_m[2] >> pb3) & 1ULL))
                    allowed ^= 1ULL << v;
            }
        }
    }
    if (!allowed) return;
    allowed &= inter_allowed(st, b, s, FULL);
    if (!allowed) return;

    while (allowed) {
        int v = __builtin_ctzll(allowed);
        allowed &= allowed - 1;
        if (s == 3) {
            array<int,4> cur_blk = {st.f[b*4], st.f[b*4+1], st.f[b*4+2], v};
            if (canon_block(cur_blk) < thresh) continue;
        }
        uint64_t save_inv[3] = {st.inv_m[0], st.inv_m[1], st.inv_m[2]};
        uint64_t save_s1 = st.s1_m;
        uint64_t save_sh[2][4];
        memcpy(save_sh, st.sh_m, sizeof(save_sh));

        bool ok = true;
        if (is_cyclic_A) {
            if (s == 1) st.s1_m |= 1ULL << B.sub[v][st.f[b*4]];
            else if (s == 2) {
                st.s1_m |= 1ULL << B.sub[v][st.f[b*4+1]];
                st.inv_m[0] |= 1ULL << B.pbit[v][st.f[b*4]];
            } else if (s == 3) {
                st.s1_m |= (1ULL << B.sub[v][st.f[b*4+2]]) | (1ULL << B.sub[st.f[b*4]][v]);
                st.inv_m[0] |= 1ULL << B.pbit[v][st.f[b*4+1]];
            }
        } else {
            if (s == 1) st.inv_m[0] |= 1ULL << B.pbit[v][st.f[b*4]];
            else if (s == 2) {
                st.inv_m[1] |= 1ULL << B.pbit[v][st.f[b*4]];
                st.inv_m[2] |= 1ULL << B.pbit[v][st.f[b*4+1]];
            } else if (s == 3) {
                st.inv_m[0] |= 1ULL << B.pbit[v][st.f[b*4+2]];
                st.inv_m[1] |= 1ULL << B.pbit[v][st.f[b*4+1]];
                st.inv_m[2] |= 1ULL << B.pbit[v][st.f[b*4]];
            }
        }
        for (int a = 0; a < b && ok; a++) {
            int r = b - a; bool fwd = (r <= 2); int ri = fwd ? (r - 1) : (4 - r);
            for (int t = 0; t < 4; t++) {
                int m = is_cyclic_A ? (fwd ? ((s - t) & 3) : ((t - s) & 3)) : (s ^ t);
                int fat = st.f[a * 4 + t];
                int d = fwd ? B.sub[v][fat] : B.sub[fat][v];
                uint64_t bit = 1ULL << d;
                if (st.sh_m[ri][m] & bit) { ok = false; break; }
                st.sh_m[ri][m] |= bit;
            }
        }
        if (ok) { st.f[pos] = v; dfs(pos + 1, st, thresh, u1_min, nodes); }
        st.inv_m[0] = save_inv[0]; st.inv_m[1] = save_inv[1]; st.inv_m[2] = save_inv[2];
        st.s1_m = save_s1;
        memcpy(st.sh_m, save_sh, sizeof(save_sh));
    }
}

void test_positive_control(bool cyc) {
    is_cyclic_A = cyc;
    vector<int> raw;
    if (cyc) {
        B.init({31});
        raw.resize(20);
        int p15 = 1;
        for (int k = 0; k < 10; k++) { raw[2*k] = p15; raw[2*k+1] = (11 * p15) % 31; p15 = (p15 * 15) % 31; }
    } else {
        B.init({37});
        raw = {0,13,36,15,7,31,20,31,2,9,33,8,17,31,31,34,19,3,4,35};
    }
    init_tables();
    array<array<int,4>, 5> blks;
    if (cyc) {
        for (int i = 0; i < 5; i++) for (int s = 0; s < 4; s++) blks[i][s] = raw[(16 * i + 5 * s) % 20];
    } else {
        for (int i = 0; i < 5; i++)
            for (int s0 = 0; s0 < 2; s0++) for (int s1 = 0; s1 < 2; s1++)
                blks[i][s0 * 2 + s1] = raw[s0 * 10 + (5 * s1 + 6 * i) % 10];
    }
    int best_c = INT_MAX, i0 = -1;
    for (int i = 0; i < 5; i++) { int c = canon_block(blks[i]); if (c < best_c) { best_c = c; i0 = i; } }
    array<array<int,4>, 5> norm_b;
    for (int i = 0; i < 5; i++) norm_b[i] = blks[(i + i0) % 5];
    int k0 = best_c >> 12, a0 = (best_c >> 6) & 63, b0 = best_c & 63;
    array<int,4> target_blk0 = cyc ? array<int,4>{0, a0, k0, b0} : array<int,4>{0, k0, a0, b0};
    array<array<int,4>, 5> final_b;
    bool got_norm = false;
    if (cyc) {
        for (int t = 0; t < 4 && !got_norm; t++) for (int sgn : {1, 3}) {
            for (const auto& au : B.autos) {
                int sh = norm_b[0][t]; array<int,4> c0;
                for (int s = 0; s < 4; s++) c0[s] = au[B.sub[norm_b[0][(t + sgn * s) & 3]][sh]];
                if (c0 == target_blk0) {
                    for (int i = 0; i < 5; i++) for (int s = 0; s < 4; s++)
                        final_b[i][s] = au[B.sub[norm_b[i][(t + sgn * s) & 3]][sh]];
                    got_norm = true; break;
                }
            }
        }
    } else {
        static const int gl[6][4] = {{0,1,2,3},{0,1,3,2},{0,2,1,3},{0,2,3,1},{0,3,1,2},{0,3,2,1}};
        for (int t = 0; t < 4 && !got_norm; t++) for (int g = 0; g < 6 && !got_norm; g++) {
            for (const auto& au : B.autos) {
                int sh = norm_b[0][t]; array<int,4> c0;
                for (int s = 0; s < 4; s++) c0[s] = au[B.sub[norm_b[0][t ^ gl[g][s]]][sh]];
                if (c0 == target_blk0) {
                    for (int i = 0; i < 5; i++) for (int s = 0; s < 4; s++)
                        final_b[i][s] = au[B.sub[norm_b[i][t ^ gl[g][s]]][sh]];
                    got_norm = true; break;
                }
            }
        }
    }
    assert(got_norm);
    int min_i = 1;
    for (int i = 2; i <= 4; i++) if (final_b[i][0] < final_b[min_i][0]) min_i = i;
    array<array<int,4>, 5> f_ord;
    for (int i = 0; i < 5; i++) f_ord[i] = final_b[(min_i * i) % 5];
    State st; memset(&st, 0, sizeof(st));
    for (int b = 0; b < 3; b++) {
        for (int s = 0; s < 4; s++) st.f[b*4 + s] = f_ord[b][s];
        uint64_t im[3] = {0,0,0}, sm = 0;
        assert(valid_block_internal(f_ord[b], im, sm));
        for (int k = 0; k < 3; k++) { assert((st.inv_m[k] & im[k]) == 0); st.inv_m[k] |= im[k]; }
        assert((st.s1_m & sm) == 0); st.s1_m |= sm;
    }
    for (int b = 1; b < 3; b++) for (int a = 0; a < b; a++) {
        int r = b - a; bool fwd = (r <= 2); int ri = fwd ? (r - 1) : (4 - r);
        for (int s = 0; s < 4; s++) for (int t = 0; t < 4; t++) {
            int m = cyc ? (fwd ? ((s - t) & 3) : ((t - s) & 3)) : (s ^ t);
            int d = fwd ? B.sub[f_ord[b][s]][f_ord[a][t]] : B.sub[f_ord[a][t]][f_ord[b][s]];
            assert(((st.sh_m[ri][m] >> d) & 1ULL) == 0);
            st.sh_m[ri][m] |= 1ULL << d;
        }
    }
    found_sol.store(false); uint64_t nodes = 0;
    dfs(12, st, best_c, f_ord[1][0], nodes);
    assert(found_sol.load());
    cout << "POS_CTRL PASS " << (cyc ? "C20->C31" : "C2xC10->C37")
         << " | thresh=" << best_c << " u1=" << f_ord[1][0] << " dfs_nodes=" << nodes << "\n" << flush;
    found_sol.store(false);
}

vector<int> parse_list(const string& s) {
    vector<int> r; stringstream ss(s); string t;
    while (getline(ss, t, ',')) if (!t.empty()) r.push_back(stoi(t));
    return r;
}

int main(int argc, char** argv) {
    if (argc >= 2 && string(argv[1]) == "--pos-ctrl") {
        test_positive_control(true);
        test_positive_control(false);
        return 0;
    }
    if (argc < 3) { cerr << "Usage: excl_20_blocks cyc|nc B_facs [max_shapes]\n"; return 1; }
    is_cyclic_A = (string(argv[1]) == "cyc");
    B.init(parse_list(argv[2]));
    int max_shapes = (argc >= 4) ? stoi(argv[3]) : 999999;
    init_tables();

    set<int> orbit_reps;
    for (int d = 0; d < B.N; d++) if (d != B.neg[d]) {
        int mn = 999;
        for (const auto& au : B.autos) mn = min(mn, au[d]);
        orbit_reps.insert(mn);
    }
    set<int> shapes;
    for (int mk : orbit_reps) {
        for (int a = 0; a < B.N; a++) for (int b = 0; b < B.N; b++) {
            array<int,4> blk = is_cyclic_A ? array<int,4>{0, a, mk, b} : array<int,4>{0, mk, a, b};
            uint64_t im[3], sm;
            if (!valid_block_internal(blk, im, sm)) continue;
            shapes.insert(canon_block(blk));
        }
    }
    vector<int> shape_vec(shapes.begin(), shapes.end());
    int use_shapes = min((int)shape_vec.size(), max_shapes);

    struct Task { array<int,4> blk0; int thresh; int u1; };
    vector<Task> tasks;
    for (int si = 0; si < use_shapes; si++) {
        int pk = shape_vec[si];
        int k = pk >> 12, a = (pk >> 6) & 63, b = pk & 63;
        array<int,4> blk0 = is_cyclic_A ? array<int,4>{0, a, k, b} : array<int,4>{0, k, a, b};
        for (int u1 = 0; u1 < B.N; u1++) tasks.push_back({blk0, pk, u1});
    }

    uint64_t total_nodes = 0;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_nodes)
    #endif
    for (size_t ti = 0; ti < tasks.size(); ti++) {
        const auto& tk = tasks[ti];
        State st; memset(&st, 0, sizeof(st));
        for (int s = 0; s < 4; s++) st.f[s] = tk.blk0[s];
        valid_block_internal(tk.blk0, st.inv_m, st.s1_m);
        st.f[4] = tk.u1;
        for (int t = 0; t < 4; t++) {
            int m = is_cyclic_A ? ((0 - t) & 3) : t;
            st.sh_m[0][m] |= 1ULL << B.sub[tk.u1][st.f[t]];
        }
        uint64_t loc = 0;
        dfs(5, st, tk.thresh, tk.u1, loc);
        total_nodes += loc;
    }
    cout << "DONE d=20 A=" << argv[1] << " B=" << argv[2]
         << " shapes=" << use_shapes << "/" << shape_vec.size()
         << " found=" << found_sol.load()
         << " nodes=" << total_nodes << "\n" << flush;
    return 0;
}
