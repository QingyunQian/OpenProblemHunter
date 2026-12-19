// Exact 7-block (C7 x C3 = C21) exhaustive solver for d = 21 into any finite
// abelian target group B of order N <= 63.
// Compile: g++ -O3 -std=c++17 [-fopenmp] excl_21_blocks.cpp -o excl_21_blocks
// Usage:
//   ./excl_21_blocks --pos-ctrl           (live positive control on C21 -> C31)
//   ./excl_21_blocks B_facs [max_shapes]  (e.g. 23, 5,5, 25, 26, 3,3,3, 3,9, 27)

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
        } else {
            array<int, 64> id{};
            for (int x = 0; x < N; x++) id[x] = x;
            autos.push_back(id);
        }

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
vector<int> canon2_tbl;
uint64_t fwd_tbl[64][8][256], bwd_tbl[64][8][256];
int nbytes;

void init_tables() {
    int N = B.N;
    canon2_tbl.assign(N * N, INT_MAX);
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
            canon2_tbl[d1 * N + d2] = (m1 << 6) | m2;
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

inline int canon_block(const array<int,3>& blk) {
    static const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    int N = B.N, best = INT_MAX;
    for (int p = 0; p < 6; p++) {
        int x0 = blk[perms[p][0]];
        int cur = canon2_tbl[B.sub[blk[perms[p][1]]][x0] * N + B.sub[blk[perms[p][2]]][x0]];
        if (cur < best) best = cur;
    }
    return best;
}

bool valid_block_internal(const array<int,3>& x, uint64_t& s1_m) {
    int d0 = B.sub[x[1]][x[0]], d1 = B.sub[x[2]][x[1]], d2 = B.sub[x[0]][x[2]];
    if (d0 == d1 || d0 == d2 || d1 == d2) return false;
    s1_m = (1ULL << d0) | (1ULL << d1) | (1ULL << d2);
    return true;
}

struct State {
    int f[21];
    uint64_t s1_m;
    uint64_t sh_m[3][3];
};

atomic<bool> found_sol(false);

inline uint64_t inter_allowed(const State& st, int b, int s, uint64_t FULL) {
    uint64_t al = FULL;
    for (int a = 0; a < b; a++) {
        int r = b - a; bool fwd = (r <= 3); int ri = fwd ? (r - 1) : (6 - r);
        for (int t = 0; t < 3; t++) {
            int m = fwd ? ((s - t + 3) % 3) : ((t - s + 3) % 3);
            uint64_t used = st.sh_m[ri][m];
            int fat = st.f[a * 3 + t];
            al &= ~(fwd ? map_fwd(fat, used) : map_bwd(fat, used));
            if (!al) return 0;
        }
    }
    return al;
}

void dfs(int pos, State& st, int thresh, uint64_t forb_s0_ge2, uint64_t& nodes) {
    if (found_sol.load(memory_order_relaxed)) return;
    nodes++;
    if (pos == 21) {
        found_sol.store(true);
        return;
    }
    int b = pos / 3, s = pos % 3;
    uint64_t FULL = (1ULL << B.N) - 1ULL;

    if (s == 0 && b >= 4) {
        if (!inter_allowed(st, b, 1, FULL)) return;
        if (!inter_allowed(st, b, 2, FULL)) return;
    }

    uint64_t allowed = FULL;
    if (s == 0 && b >= 2) allowed &= ~forb_s0_ge2;
    if (s == 1) {
        allowed &= ~map_fwd(st.f[b * 3], st.s1_m);
    } else if (s == 2) {
        allowed &= ~map_fwd(st.f[b * 3 + 1], st.s1_m);
        allowed &= ~map_bwd(st.f[b * 3], st.s1_m);
        int x0 = st.f[b * 3], x1 = st.f[b * 3 + 1];
        uint64_t tmp = allowed;
        while (tmp) {
            int v = __builtin_ctzll(tmp); tmp &= tmp - 1;
            if (B.sub[v][x1] == B.sub[x0][v]) allowed ^= 1ULL << v;
        }
    }
    if (!allowed) return;
    allowed &= inter_allowed(st, b, s, FULL);
    if (!allowed) return;

    while (allowed) {
        int v = __builtin_ctzll(allowed);
        allowed &= allowed - 1;
        if (s == 2) {
            array<int,3> cur = {st.f[b*3], st.f[b*3+1], v};
            if (canon_block(cur) < thresh) continue;
        }
        uint64_t save_s1 = st.s1_m;
        uint64_t save_sh[3][3];
        memcpy(save_sh, st.sh_m, sizeof(save_sh));

        bool ok = true;
        if (s == 1) st.s1_m |= 1ULL << B.sub[v][st.f[b*3]];
        else if (s == 2) st.s1_m |= (1ULL << B.sub[v][st.f[b*3+1]]) | (1ULL << B.sub[st.f[b*3]][v]);

        for (int a = 0; a < b && ok; a++) {
            int r = b - a; bool fwd = (r <= 3); int ri = fwd ? (r - 1) : (6 - r);
            for (int t = 0; t < 3; t++) {
                int m = fwd ? ((s - t + 3) % 3) : ((t - s + 3) % 3);
                int fat = st.f[a * 3 + t];
                int d = fwd ? B.sub[v][fat] : B.sub[fat][v];
                uint64_t bit = 1ULL << d;
                if (st.sh_m[ri][m] & bit) { ok = false; break; }
                st.sh_m[ri][m] |= bit;
            }
        }
        if (ok) { st.f[pos] = v; dfs(pos + 1, st, thresh, forb_s0_ge2, nodes); }
        st.s1_m = save_s1;
        memcpy(st.sh_m, save_sh, sizeof(save_sh));
    }
}

void test_positive_control() {
    B.init({31});
    init_tables();
    vector<int> raw = {0,22,12,8,25,7,30,18,23,16,19,19,16,23,18,30,7,25,8,12,22};
    array<array<int,3>, 7> blks;
    for (int i = 0; i < 7; i++) for (int s = 0; s < 3; s++) blks[i][s] = raw[(15 * i + 7 * s) % 21];
    int best_c = INT_MAX, i0 = -1;
    for (int i = 0; i < 7; i++) { int c = canon_block(blks[i]); if (c < best_c) { best_c = c; i0 = i; } }
    array<array<int,3>, 7> norm_b;
    for (int i = 0; i < 7; i++) norm_b[i] = blks[(i + i0) % 7];
    array<int,3> target0 = {0, best_c >> 6, best_c & 63};
    static const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    array<array<int,3>, 7> final_b;
    bool got = false;
    for (int p = 0; p < 6 && !got; p++) for (const auto& au : B.autos) {
        int sh = norm_b[0][perms[p][0]]; array<int,3> c0;
        for (int s = 0; s < 3; s++) c0[s] = au[B.sub[norm_b[0][perms[p][s]]][sh]];
        if (c0 == target0) {
            for (int i = 0; i < 7; i++) for (int s = 0; s < 3; s++)
                final_b[i][s] = au[B.sub[norm_b[i][perms[p][s]]][sh]];
            got = true; break;
        }
    }
    assert(got);
    int min_i = 1;
    for (int i = 2; i <= 6; i++) if (final_b[i][0] < final_b[min_i][0]) min_i = i;
    array<array<int,3>, 7> f_ord;
    for (int i = 0; i < 7; i++) f_ord[i] = final_b[(min_i * i) % 7];
    State st; memset(&st, 0, sizeof(st));
    for (int b = 0; b < 4; b++) {
        for (int s = 0; s < 3; s++) st.f[b*3 + s] = f_ord[b][s];
        uint64_t sm; assert(valid_block_internal(f_ord[b], sm));
        assert((st.s1_m & sm) == 0); st.s1_m |= sm;
    }
    for (int b = 1; b < 4; b++) for (int a = 0; a < b; a++) {
        int r = b - a; bool fwd = (r <= 3); int ri = fwd ? (r - 1) : (6 - r);
        for (int s = 0; s < 3; s++) for (int t = 0; t < 3; t++) {
            int m = fwd ? ((s - t + 3) % 3) : ((t - s + 3) % 3);
            int d = fwd ? B.sub[f_ord[b][s]][f_ord[a][t]] : B.sub[f_ord[a][t]][f_ord[b][s]];
            assert(((st.sh_m[ri][m] >> d) & 1ULL) == 0);
            st.sh_m[ri][m] |= 1ULL << d;
        }
    }
    uint64_t forb = (1ULL << f_ord[1][0]) - 1ULL;
    found_sol.store(false); uint64_t nodes = 0;
    dfs(12, st, best_c, forb, nodes);
    assert(found_sol.load());
    cout << "POS_CTRL PASS C21->C31 | thresh=" << best_c << " u1=" << f_ord[1][0] << " dfs_nodes=" << nodes << "\n" << flush;
    found_sol.store(false);
}

vector<int> parse_list(const string& s) {
    vector<int> r; stringstream ss(s); string t;
    while (getline(ss, t, ',')) if (!t.empty()) r.push_back(stoi(t));
    return r;
}

int main(int argc, char** argv) {
    if (argc >= 2 && string(argv[1]) == "--pos-ctrl") { test_positive_control(); return 0; }
    if (argc < 2) { cerr << "Usage: excl_21_blocks B_facs [max_shapes]\n"; return 1; }
    B.init(parse_list(argv[1]));
    int max_shapes = (argc >= 3) ? stoi(argv[2]) : 999999;
    init_tables();

    set<int> orbit_reps;
    for (int d = 0; d < B.N; d++) orbit_reps.insert(canon2_tbl[d * B.N] >> 6);
    set<int> shapes;
    for (int m1 : orbit_reps) {
        for (int y2 = 0; y2 < B.N; y2++) {
            array<int,3> blk = {0, m1, y2};
            uint64_t sm;
            if (!valid_block_internal(blk, sm)) continue;
            shapes.insert(canon_block(blk));
        }
    }
    vector<int> shape_vec(shapes.begin(), shapes.end());
    int use_shapes = min((int)shape_vec.size(), max_shapes);

    struct Task { array<int,3> blk0; int thresh; int u1; int v4; uint64_t forb_s0_ge2; };
    vector<Task> tasks;
    uint64_t FULL = (1ULL << B.N) - 1ULL;

    for (int si = 0; si < use_shapes; si++) {
        int pk = shape_vec[si];
        array<int,3> blk0 = {0, pk >> 6, pk & 63};
        vector<int> stab_auts;
        for (size_t ai = 0; ai < B.autos.size(); ai++) {
            const auto& au = B.autos[ai];
            if ((au[blk0[1]] == blk0[1] && au[blk0[2]] == blk0[2]) ||
                (au[blk0[1]] == blk0[2] && au[blk0[2]] == blk0[1]))
                stab_auts.push_back((int)ai);
        }
        vector<int> min_stab(B.N, 999);
        for (int u = 0; u < B.N; u++)
            for (int ai : stab_auts) min_stab[u] = min(min_stab[u], B.autos[ai][u]);

        uint64_t s1_0;
        valid_block_internal(blk0, s1_0);
        for (int u1 = 0; u1 < B.N; u1++) {
            if (min_stab[u1] != u1) continue;
            uint64_t forb = 0;
            for (int v = 0; v < B.N; v++) if (min_stab[v] < u1) forb |= 1ULL << v;
            uint64_t sh0[3] = {0, 0, 0};
            for (int t = 0; t < 3; t++) sh0[(0 - t + 3) % 3] |= 1ULL << B.sub[u1][blk0[t]];
            uint64_t al4 = FULL & ~map_fwd(u1, s1_0);
            for (int t = 0; t < 3; t++) al4 &= ~map_fwd(blk0[t], sh0[(1 - t + 3) % 3]);
            while (al4) {
                int v4 = __builtin_ctzll(al4); al4 &= al4 - 1;
                tasks.push_back({blk0, pk, u1, v4, forb});
            }
        }
    }

    uint64_t total_nodes = 0;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_nodes)
    #endif
    for (size_t ti = 0; ti < tasks.size(); ti++) {
        const auto& tk = tasks[ti];
        State st; memset(&st, 0, sizeof(st));
        for (int s = 0; s < 3; s++) st.f[s] = tk.blk0[s];
        valid_block_internal(tk.blk0, st.s1_m);
        st.f[3] = tk.u1;
        for (int t = 0; t < 3; t++) st.sh_m[0][(0 - t + 3) % 3] |= 1ULL << B.sub[tk.u1][st.f[t]];
        st.f[4] = tk.v4;
        st.s1_m |= 1ULL << B.sub[tk.v4][tk.u1];
        bool ok = true;
        for (int t = 0; t < 3; t++) {
            int m = (1 - t + 3) % 3;
            uint64_t bit = 1ULL << B.sub[tk.v4][st.f[t]];
            if (st.sh_m[0][m] & bit) { ok = false; break; }
            st.sh_m[0][m] |= bit;
        }
        if (ok) {
            uint64_t loc = 0;
            dfs(5, st, tk.thresh, tk.forb_s0_ge2, loc);
            total_nodes += loc;
        }
    }
    cout << "DONE d=21 B=" << argv[1]
         << " shapes=" << use_shapes << "/" << shape_vec.size()
         << " found=" << found_sol.load()
         << " nodes=" << total_nodes << "\n" << flush;
    return 0;
}
