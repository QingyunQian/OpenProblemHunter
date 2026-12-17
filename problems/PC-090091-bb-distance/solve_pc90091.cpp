#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

using namespace std;

static constexpr int N = 1080;
static constexpr int HALF = 540;
static constexpr int M = 540;
static constexpr int NW = 17;  // 17 * 64 = 1088 >= 1080
static constexpr int MW = 9;   // 9 * 64 = 576 >= 540

struct VecN {
    uint64_t w[NW]{};
    inline void clear() { memset(w, 0, sizeof(w)); }
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
    inline int get(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    inline void xor_with(const VecN& o) { for (int k = 0; k < NW; ++k) w[k] ^= o.w[k]; }
    inline void or_with(const VecN& o) { for (int k = 0; k < NW; ++k) w[k] |= o.w[k]; }
    inline int popcnt() const { int s = 0; for (int k = 0; k < NW; ++k) s += __builtin_popcountll(w[k]); return s; }
    inline int dot(const VecN& o) const { int s = 0; for (int k = 0; k < NW; ++k) s ^= (__builtin_popcountll(w[k] & o.w[k]) & 1); return s; }
    inline int highest_bit() const { for (int k = NW - 1; k >= 0; --k) if (w[k]) return (k << 6) + 63 - __builtin_clzll(w[k]); return -1; }
};

struct VecM {
    uint64_t w[MW]{};
    inline void clear() { memset(w, 0, sizeof(w)); }
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void flip(int i) { w[i >> 6] ^= (1ULL << (i & 63)); }
    inline int get(int i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    inline void xor_with(const VecM& o) { for (int k = 0; k < MW; ++k) w[k] ^= o.w[k]; }
    inline int popcnt() const { int s = 0; for (int k = 0; k < MW; ++k) s += __builtin_popcountll(w[k]); return s; }
    inline bool operator==(const VecM& o) const { for (int k = 0; k < MW; ++k) if (w[k] != o.w[k]) return false; return true; }
    inline bool is_zero() const { uint64_t a = 0; for (int k = 0; k < MW; ++k) a |= w[k]; return a == 0; }
    inline uint64_t hash64() const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int k = 0; k < MW; ++k) h ^= w[k] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

static vector<VecN> load_mat(const string& path) {
    ifstream fin(path);
    if (!fin) { cerr << "Failed to open " << path << "\n"; exit(2); }
    vector<VecN> res;
    string line;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        VecN v; int col = 0;
        for (char ch : line) {
            if (ch == '0' || ch == '1') {
                if (col >= N) { cerr << "Column count > " << N << "\n"; exit(2); }
                if (ch == '1') v.set(col);
                ++col;
            }
        }
        if (col != N) { cerr << "Unexpected column count " << col << " in " << path << "\n"; exit(2); }
        res.push_back(v);
    }
    return res;
}

static vector<pair<int, VecN>> gf2_rref(const vector<VecN>& rows) {
    vector<pair<int, VecN>> piv;
    for (auto v : rows) {
        for (auto& [p, pv] : piv) if (v.get(p)) v.xor_with(pv);
        int hb = v.highest_bit();
        if (hb >= 0) piv.push_back({hb, v});
    }
    return piv;
}

static bool in_span(VecN v, const vector<pair<int, VecN>>& piv) {
    for (auto& [p, pv] : piv) if (v.get(p)) v.xor_with(pv);
    return v.highest_bit() < 0;
}

static vector<VecN> nullspace(const vector<VecN>& rows) {
    auto piv = gf2_rref(rows);
    for (int i = 0; i < (int)piv.size(); ++i)
        for (int j = 0; j < (int)piv.size(); ++j)
            if (i != j && piv[j].second.get(piv[i].first)) piv[j].second.xor_with(piv[i].second);
    vector<bool> is_piv(N, false);
    for (auto& [p, _] : piv) is_piv[p] = true;
    vector<VecN> ns;
    for (int fc = 0; fc < N; ++fc) {
        if (is_piv[fc]) continue;
        VecN v; v.set(fc);
        for (auto& [p, pv] : piv) if (pv.get(fc)) v.set(p);
        ns.push_back(v);
    }
    return ns;
}

static VecN g_hz_rows[M];
static vector<VecN> g_lz_basis;
static int g_k = 0;
static VecM g_hz_cols[N];
static array<int, 6> g_row_adj[M];
static array<int, 3> g_col_adj[N];
static int g_bfs_rank[M];
static int g_shift_add[HALF][HALF], g_shift_sub[HALF][HALF];
static uint64_t g_rand_row_hash[M];

static constexpr int HT_SIZE = 4096;
struct HTEntry { VecM col; int q = -1; } g_col_ht[HT_SIZE];
static void init_col_ht() {
    for (int i = 0; i < HT_SIZE; ++i) g_col_ht[i].q = -1;
    for (int q = 0; q < N; ++q) {
        uint32_t h = (uint32_t)(g_hz_cols[q].hash64() & (HT_SIZE - 1));
        while (g_col_ht[h].q != -1) h = (h + 1) & (HT_SIZE - 1);
        g_col_ht[h] = {g_hz_cols[q], q};
    }
}
static inline int lookup_col(const VecM& s) {
    uint32_t h = (uint32_t)(s.hash64() & (HT_SIZE - 1));
    while (g_col_ht[h].q != -1) {
        if (g_col_ht[h].col == s) return g_col_ht[h].q;
        h = (h + 1) & (HT_SIZE - 1);
    }
    return -1;
}

static inline uint64_t sig_k(const VecN& v) {
    uint64_t s = 0;
    for (int i = 0; i < g_k; ++i) if (v.dot(g_lz_basis[i])) s |= (1ULL << i);
    return s;
}

struct BlockAT {
    int cols[180], rows[180];
    VecN ker[4096];
    uint64_t ker_sig[4096];
    int ker_wt[4096];
    int min_nz_wt = 999, rank = 0;
    vector<VecM> parity_checks_on_s;
    VecN inv_cols[180];
} g_blocks[3];

static void init_blocks() {
    for (int c = 0; c < 3; ++c) {
        BlockAT& B = g_blocks[c];
        int ci = 0, ri = 0;
        for (int i = c; i < 18; i += 3)
            for (int j = 0; j < 30; ++j) {
                B.cols[ci++] = HALF + i * 30 + j;
                B.rows[ri++] = i * 30 + j;
            }
        struct Eq { uint64_t var[3]{}; uint64_t rhs[3]{}; };
        auto sb = [](uint64_t* a, int i) { a[i >> 6] |= (1ULL << (i & 63)); };
        auto gb = [](const uint64_t* a, int i) -> int { return (a[i >> 6] >> (i & 63)) & 1; };
        auto xeq = [](Eq& d, const Eq& s) { for (int k = 0; k < 3; ++k) { d.var[k] ^= s.var[k]; d.rhs[k] ^= s.rhs[k]; } };
        vector<Eq> eqs(180);
        for (int r = 0; r < 180; ++r) {
            for (int lc = 0; lc < 180; ++lc) if (g_hz_rows[B.rows[r]].get(B.cols[lc])) sb(eqs[r].var, lc);
            sb(eqs[r].rhs, r);
        }
        vector<int> piv_var(180, -1);
        int cur = 0;
        for (int lc = 0; lc < 180 && cur < 180; ++lc) {
            int f = -1;
            for (int r = cur; r < 180; ++r) if (gb(eqs[r].var, lc)) { f = r; break; }
            if (f == -1) continue;
            if (f != cur) swap(eqs[f], eqs[cur]);
            for (int r = 0; r < 180; ++r) if (r != cur && gb(eqs[r].var, lc)) xeq(eqs[r], eqs[cur]);
            piv_var[cur] = lc;
            ++cur;
        }
        B.rank = cur;
        B.parity_checks_on_s.clear();
        for (int r = cur; r < 180; ++r) {
            VecM pc;
            for (int lr = 0; lr < 180; ++lr) if (gb(eqs[r].rhs, lr)) pc.set(B.rows[lr]);
            B.parity_checks_on_s.push_back(pc);
        }
        vector<bool> is_pv(180, false);
        for (int r = 0; r < cur; ++r) is_pv[piv_var[r]] = true;
        vector<VecN> kb;
        for (int fc = 0; fc < 180; ++fc) {
            if (!is_pv[fc]) {
                VecN kv; kv.set(B.cols[fc]);
                for (int r = 0; r < cur; ++r) if (gb(eqs[r].var, fc)) kv.set(B.cols[piv_var[r]]);
                kb.push_back(kv);
            }
        }
        assert((int)kb.size() == 12);
        B.ker[0].clear(); B.ker_sig[0] = 0; B.ker_wt[0] = 0; B.min_nz_wt = 999;
        for (int m = 1; m < 4096; ++m) {
            int lsb = __builtin_ctz(m);
            B.ker[m] = B.ker[m ^ (1 << lsb)];
            B.ker[m].xor_with(kb[lsb]);
            B.ker_wt[m] = B.ker[m].popcnt();
            B.ker_sig[m] = sig_k(B.ker[m]);
            if (B.ker_wt[m] < B.min_nz_wt) B.min_nz_wt = B.ker_wt[m];
        }
        for (int lr = 0; lr < 180; ++lr) {
            B.inv_cols[lr].clear();
            for (int r = 0; r < cur; ++r) if (gb(eqs[r].rhs, lr)) B.inv_cols[lr].set(B.cols[piv_var[r]]);
        }
    }
}

static bool solve_R_exact(const VecM& syn, const VecN& known1, const VecN& unknown, int w_cur, int w_lim, VecN* out_wit) {
    for (int c = 0; c < 3; ++c) {
        for (const VecM& pc : g_blocks[c].parity_checks_on_s) {
            int p = 0;
            for (int k = 0; k < MW; ++k) p ^= (__builtin_popcountll(syn.w[k] & pc.w[k]) & 1);
            if (p) return false;
        }
    }
    uint64_t sig_L = sig_k(known1);
    int rem = w_lim - w_cur;
    struct Cand { int wt; uint64_t sig; int mask; };
    vector<Cand> cands[3];
    VecN part[3];
    int min_w[3];
    for (int c = 0; c < 3; ++c) {
        const BlockAT& B = g_blocks[c];
        part[c].clear();
        for (int lr = 0; lr < 180; ++lr) if (syn.get(B.rows[lr])) part[c].xor_with(B.inv_cols[lr]);
        VecN bmask; bmask.clear();
        for (int lc = 0; lc < 180; ++lc) bmask.set(B.cols[lc]);
        VecN fix1, fix0;
        for (int k = 0; k < NW; ++k) {
            fix1.w[k] = known1.w[k] & bmask.w[k];
            fix0.w[k] = (~(known1.w[k] | unknown.w[k])) & bmask.w[k];
        }
        int already1 = fix1.popcnt(), min_add = 999;
        for (int m = 0; m < 4096; ++m) {
            VecN v = part[c]; v.xor_with(B.ker[m]);
            bool ok = true;
            for (int k = 0; k < NW; ++k) if (((v.w[k] & fix1.w[k]) != fix1.w[k]) || (v.w[k] & fix0.w[k])) { ok = false; break; }
            if (!ok) continue;
            int add_w = v.popcnt() - already1;
            if (add_w <= rem) {
                if (add_w < min_add) min_add = add_w;
                cands[c].push_back({add_w, sig_k(v) ^ sig_k(fix1), m});
            }
        }
        if (cands[c].empty()) return false;
        min_w[c] = min_add;
    }
    if (min_w[0] + min_w[1] + min_w[2] > rem) return false;
    for (auto& a : cands[0]) {
        if (a.wt + min_w[1] + min_w[2] > rem) continue;
        for (auto& b : cands[1]) {
            if (a.wt + b.wt + min_w[2] > rem) continue;
            for (auto& cc : cands[2]) {
                if (a.wt + b.wt + cc.wt <= rem && (sig_L ^ a.sig ^ b.sig ^ cc.sig) != 0) {
                    if (out_wit) {
                        VecN full = known1;
                        for (int blk = 0; blk < 3; ++blk) {
                            int m = (blk == 0 ? a.mask : (blk == 1 ? b.mask : cc.mask));
                            VecN v = part[blk]; v.xor_with(g_blocks[blk].ker[m]);
                            full.or_with(v);
                        }
                        *out_wit = full;
                    }
                    return true;
                }
            }
        }
    }
    return false;
}

struct MISCtx {
    uint64_t adj[40]; int best; uint64_t best_mask;
    void search(uint64_t cand, uint64_t cur_mask, int cur_sz) {
        if (cur_sz + __builtin_popcountll(cand) <= best) return;
        if (cand == 0) { best = cur_sz; best_mask = cur_mask; return; }
        int v = __builtin_ctzll(cand); cand &= ~(1ULL << v);
        search(cand & ~adj[v], cur_mask | (1ULL << v), cur_sz + 1);
        search(cand, cur_mask, cur_sz);
    }
};

struct Solver {
    int w_lim = 0, q2 = 0;
    bool use_erasure = true;
    VecN forbid_on_1[HALF];
    VecN unknown, known1;
    VecM syn;
    uint8_t unk_cnt[M];
    int w_cur = 0, s_cnt = 0;
    struct UndoAssign { int q; uint8_t val; };
    vector<UndoAssign> undo_stack;
    uint16_t prop_q[1200]; int prop_head = 0, prop_tail = 0;
    uint64_t nodes = 0, er_calls = 0, er_prunes = 0;
    atomic<bool>* found_flag = nullptr;
    bool has_witness = false;
    VecN witness;

    struct Row { uint64_t c[2]; uint64_t t[7]; uint8_t deg; uint8_t active; uint8_t rhs; };
    Row er_mat[390];
    int er_row_to_ti[M];
    uint64_t er_phi_chk[M];

    Solver() {
        memset(er_row_to_ti, -1, sizeof(er_row_to_ti));
        for (int r = 0; r < M; ++r) er_phi_chk[r] = g_rand_row_hash[r];
    }

    void init_root(int q2v) {
        q2 = q2v;
        for (int q = 0; q < HALF; ++q) {
            forbid_on_1[q].clear();
            for (int t = 1; t < q2; ++t) {
                forbid_on_1[q].set(g_shift_add[q][t]);
                forbid_on_1[q].set(g_shift_sub[t][q]);
            }
        }
        unknown.clear(); for (int q = 0; q < N; ++q) unknown.set(q);
        known1.clear(); syn.clear();
        for (int r = 0; r < M; ++r) unk_cnt[r] = 6;
        w_cur = s_cnt = 0;
        undo_stack.clear();
    }

    inline size_t save_ckpt() const { return undo_stack.size(); }
    inline void rollback(size_t ckpt) {
        while (undo_stack.size() > ckpt) {
            int q = undo_stack.back().q; uint8_t val = undo_stack.back().val;
            unknown.set(q);
            for (int i = 0; i < 3; ++i) ++unk_cnt[g_col_adj[q][i]];
            if (val == 1) {
                known1.reset(q); --w_cur;
                for (int i = 0; i < 3; ++i) {
                    int c = g_col_adj[q][i];
                    if (syn.get(c)) --s_cnt; else ++s_cnt;
                    syn.flip(c);
                }
            }
            undo_stack.pop_back();
        }
    }

    inline bool set_var(int q, uint8_t val) {
        if (!unknown.get(q)) return known1.get(q) == val;
        if (val == 1 && w_cur + 1 > w_lim) return false;
        if (val == 1 && q < HALF && q2 > 0) {
            for (int k = 0; k < 9; ++k) if (known1.w[k] & forbid_on_1[q].w[k]) return false;
        }
        unknown.reset(q);
        if (val == 1) {
            known1.set(q); ++w_cur;
            for (int i = 0; i < 3; ++i) {
                int c = g_col_adj[q][i];
                if (syn.get(c)) --s_cnt; else ++s_cnt;
                syn.flip(c);
            }
        }
        bool ok = true;
        for (int i = 0; i < 3; ++i) {
            int c = g_col_adj[q][i];
            --unk_cnt[c];
            if (unk_cnt[c] == 0 && syn.get(c)) ok = false;
            else if (unk_cnt[c] == 1) prop_q[prop_tail++] = (uint16_t)c;
        }
        undo_stack.push_back({q, val});
        if (!ok) return false;
        if (val == 1 && q < HALF && q2 > 0) {
            for (int k = 0; k < 9; ++k) {
                uint64_t f = unknown.w[k] & forbid_on_1[q].w[k];
                while (f) {
                    int qp = (k << 6) + __builtin_ctzll(f);
                    f &= f - 1;
                    if (qp < HALF && !set_var(qp, 0)) return false;
                }
            }
        }
        return true;
    }

    inline bool propagate() {
        while (prop_head < prop_tail) {
            int c = prop_q[prop_head++];
            if (unk_cnt[c] == 0) { if (syn.get(c)) return false; continue; }
            if (unk_cnt[c] != 1) continue;
            for (int k = 0; k < 6; ++k) if (unknown.get(g_row_adj[c][k])) {
                if (!set_var(g_row_adj[c][k], (uint8_t)syn.get(c))) return false;
                break;
            }
        }
        return true;
    }

    bool cercelescu_erasure_prunes(int extra, const VecN& R_mask, const int* R_cols, int nR) {
        ++er_calls;
        int t_rows[390], nt = 0;
        for (int ci = 0; ci < nR; ++ci) {
            int q = R_cols[ci];
            for (int k = 0; k < 3; ++k) {
                int r = g_col_adj[q][k];
                if (er_row_to_ti[r] == -1) { er_row_to_ti[r] = nt; t_rows[nt++] = r; }
            }
        }
        int unt_unsat = 0, unt_r[12];
        for (int k = 0; k < MW; ++k) {
            uint64_t w = syn.w[k];
            while (w) {
                int r = (k << 6) + __builtin_ctzll(w); w &= w - 1;
                if (er_row_to_ti[r] == -1) { if (unt_unsat < 12) unt_r[unt_unsat] = r; ++unt_unsat; }
            }
        }
        auto cleanup = [&]() {
            for (int ti = 0; ti < nt; ++ti) {
                int r = t_rows[ti];
                er_row_to_ti[r] = -1;
                er_phi_chk[r] = g_rand_row_hash[r];
            }
        };
        if (unt_unsat > 3 * extra) {
            for (int ti = 0; ti < nt; ++ti) er_row_to_ti[t_rows[ti]] = -1;
            ++er_prunes; return true;
        }

        int col_r[128][3]; uint8_t col_rc[128];
        memset(col_rc, 0, nR);
        if (extra == 0) {
            for (int ti = 0; ti < nt; ++ti) {
                er_mat[ti].c[0] = er_mat[ti].c[1] = 0; er_mat[ti].deg = 0; er_mat[ti].active = 1;
                er_mat[ti].rhs = (uint8_t)syn.get(t_rows[ti]);
            }
            for (int ci = 0; ci < nR; ++ci) {
                int q = R_cols[ci];
                for (int k = 0; k < 3; ++k) {
                    int ti = er_row_to_ti[g_col_adj[q][k]];
                    er_mat[ti].c[ci >> 6] |= (1ULL << (ci & 63));
                    ++er_mat[ti].deg;
                    col_r[ci][col_rc[ci]++] = ti;
                }
            }
            uint16_t pq[390]; int ph = 0, pt = 0;
            for (int ti = 0; ti < nt; ++ti) if (er_mat[ti].deg == 1) pq[pt++] = ti;
            bool col_elim[128]; memset(col_elim, 0, nR);
            while (ph < pt) {
                int ti = pq[ph++];
                if (!er_mat[ti].active || er_mat[ti].deg != 1) continue;
                int ci = er_mat[ti].c[0] ? __builtin_ctzll(er_mat[ti].c[0]) : (64 + __builtin_ctzll(er_mat[ti].c[1]));
                if (col_elim[ci]) continue;
                col_elim[ci] = true; er_mat[ti].active = 0;
                for (int j = 0; j < col_rc[ci]; ++j) {
                    int tr = col_r[ci][j];
                    if (tr == ti || !er_mat[tr].active) continue;
                    int w = ci >> 6; uint64_t b = 1ULL << (ci & 63);
                    if (er_mat[tr].c[w] & b) {
                        er_mat[tr].c[w] ^= b; --er_mat[tr].deg; er_mat[tr].rhs ^= er_mat[ti].rhs;
                        if (er_mat[tr].deg == 0 && er_mat[tr].rhs) {
                            for (int x = 0; x < nt; ++x) er_row_to_ti[t_rows[x]] = -1;
                            ++er_prunes; return true;
                        }
                        if (er_mat[tr].deg == 1) pq[pt++] = tr;
                    }
                }
            }
            int core_idx[390], ncore = 0;
            for (int ti = 0; ti < nt; ++ti) if (er_mat[ti].active) core_idx[ncore++] = ti;
            int cur = 0;
            for (int ci = 0; ci < nR && cur < ncore; ++ci) {
                if (col_elim[ci]) continue;
                int w = ci >> 6; uint64_t b = 1ULL << (ci & 63);
                int f = -1; for (int r = cur; r < ncore; ++r) if (er_mat[core_idx[r]].c[w] & b) { f = r; break; }
                if (f == -1) continue;
                if (f != cur) swap(core_idx[f], core_idx[cur]);
                int piv_ti = core_idx[cur]; uint64_t mc0 = er_mat[piv_ti].c[0], mc1 = er_mat[piv_ti].c[1]; uint8_t mr = er_mat[piv_ti].rhs;
                for (int r = cur + 1; r < ncore; ++r) {
                    int r_ti = core_idx[r];
                    if (er_mat[r_ti].c[w] & b) { er_mat[r_ti].c[0] ^= mc0; er_mat[r_ti].c[1] ^= mc1; er_mat[r_ti].rhs ^= mr; }
                }
                ++cur;
            }
            bool bad = false;
            for (int j = cur; j < ncore; ++j) if (er_mat[core_idx[j]].rhs) { bad = true; break; }
            for (int ti = 0; ti < nt; ++ti) er_row_to_ti[t_rows[ti]] = -1;
            if (bad) { ++er_prunes; return true; }
            return false;
        }

        int nw_t = (nt + 63) >> 6;
        for (int ti = 0; ti < nt; ++ti) {
            er_mat[ti].c[0] = er_mat[ti].c[1] = 0; er_mat[ti].deg = 0; er_mat[ti].active = 1;
            for (int k = 0; k < nw_t; ++k) er_mat[ti].t[k] = 0;
            er_mat[ti].t[ti >> 6] = 1ULL << (ti & 63);
        }
        for (int ci = 0; ci < nR; ++ci) {
            int q = R_cols[ci];
            for (int k = 0; k < 3; ++k) {
                int ti = er_row_to_ti[g_col_adj[q][k]];
                er_mat[ti].c[ci >> 6] |= (1ULL << (ci & 63));
                ++er_mat[ti].deg;
                col_r[ci][col_rc[ci]++] = ti;
            }
        }
        uint16_t pq[390]; int ph = 0, pt = 0;
        for (int ti = 0; ti < nt; ++ti) if (er_mat[ti].deg == 1) pq[pt++] = ti;
        bool col_elim[128]; memset(col_elim, 0, nR);
        while (ph < pt) {
            int ti = pq[ph++];
            if (!er_mat[ti].active || er_mat[ti].deg != 1) continue;
            int ci = er_mat[ti].c[0] ? __builtin_ctzll(er_mat[ti].c[0]) : (64 + __builtin_ctzll(er_mat[ti].c[1]));
            if (col_elim[ci]) continue;
            col_elim[ci] = true; er_mat[ti].active = 0;
            for (int j = 0; j < col_rc[ci]; ++j) {
                int tr = col_r[ci][j];
                if (tr == ti || !er_mat[tr].active) continue;
                int w = ci >> 6; uint64_t b = 1ULL << (ci & 63);
                if (er_mat[tr].c[w] & b) {
                    er_mat[tr].c[w] ^= b; --er_mat[tr].deg;
                    for (int k = 0; k < nw_t; ++k) er_mat[tr].t[k] ^= er_mat[ti].t[k];
                    if (er_mat[tr].deg == 1) pq[pt++] = tr;
                }
            }
        }
        int core_idx[390], ncore = 0;
        for (int ti = 0; ti < nt; ++ti) if (er_mat[ti].active) core_idx[ncore++] = ti;
        int cur = 0;
        for (int ci = 0; ci < nR && cur < ncore; ++ci) {
            if (col_elim[ci]) continue;
            int w = ci >> 6; uint64_t b = 1ULL << (ci & 63);
            int f = -1; for (int r = cur; r < ncore; ++r) if (er_mat[core_idx[r]].c[w] & b) { f = r; break; }
            if (f == -1) continue;
            if (f != cur) swap(core_idx[f], core_idx[cur]);
            int piv_ti = core_idx[cur]; uint64_t mc0 = er_mat[piv_ti].c[0], mc1 = er_mat[piv_ti].c[1];
            for (int r = cur + 1; r < ncore; ++r) {
                int r_ti = core_idx[r];
                if (er_mat[r_ti].c[w] & b) {
                    er_mat[r_ti].c[0] ^= mc0; er_mat[r_ti].c[1] ^= mc1;
                    for (int k = 0; k < nw_t; ++k) er_mat[r_ti].t[k] ^= er_mat[piv_ti].t[k];
                }
            }
            ++cur;
        }
        for (int ti = 0; ti < nt; ++ti) er_phi_chk[t_rows[ti]] = 0ULL;
        for (int j = cur; j < ncore; ++j) {
            int j_ti = core_idx[j]; uint64_t wj = g_rand_row_hash[j];
            for (int k = 0; k < nw_t; ++k) {
                uint64_t bits = er_mat[j_ti].t[k];
                while (bits) { int ti = (k << 6) + __builtin_ctzll(bits); bits &= bits - 1; er_phi_chk[t_rows[ti]] ^= wj; }
            }
        }
        uint64_t fp_syn = 0;
        for (int k = 0; k < MW; ++k) {
            uint64_t w = syn.w[k];
            while (w) { int r = (k << 6) + __builtin_ctzll(w); w &= w - 1; fp_syn ^= er_phi_chk[r]; }
        }
        if (fp_syn == 0) { cleanup(); return false; }

        if (extra == 1) {
            bool ok = false;
            if (unt_unsat > 0) {
                if (unt_unsat <= 3) {
                    int r0 = unt_r[0];
                    for (int k = 0; k < 6; ++k) {
                        int q = g_row_adj[r0][k];
                        if (unknown.get(q) && !R_mask.get(q)) {
                            if ((er_phi_chk[g_col_adj[q][0]] ^ er_phi_chk[g_col_adj[q][1]] ^ er_phi_chk[g_col_adj[q][2]]) == fp_syn) { ok = true; break; }
                        }
                    }
                }
            } else {
                for (int k = 0; k < NW; ++k) {
                    uint64_t ebits = unknown.w[k] & ~R_mask.w[k];
                    while (ebits) {
                        int q = (k << 6) + __builtin_ctzll(ebits); ebits &= ebits - 1;
                        if (er_row_to_ti[g_col_adj[q][0]] == -1 || er_row_to_ti[g_col_adj[q][1]] == -1 || er_row_to_ti[g_col_adj[q][2]] == -1) continue;
                        if ((er_phi_chk[g_col_adj[q][0]] ^ er_phi_chk[g_col_adj[q][1]] ^ er_phi_chk[g_col_adj[q][2]]) == fp_syn) { ok = true; break; }
                    }
                    if (ok) break;
                }
            }
            cleanup();
            if (!ok) { ++er_prunes; return true; }
            return false;
        }

        auto test_extra2 = [&](uint64_t target_fp, int u_cnt, const int* u_list, int ban1, const VecM& cur_syn) -> bool {
            if (target_fp == 0) return true;
            if (u_cnt > 6) return false;
            if (u_cnt > 0) {
                uint64_t targets[6]; int ntarg = 0;
                int r0 = u_list[0];
                for (int k = 0; k < 6; ++k) {
                    int q1 = g_row_adj[r0][k];
                    if (q1 == ban1 || !unknown.get(q1) || R_mask.get(q1)) continue;
                    uint64_t fp1 = er_phi_chk[g_col_adj[q1][0]] ^ er_phi_chk[g_col_adj[q1][1]] ^ er_phi_chk[g_col_adj[q1][2]];
                    uint64_t need = target_fp ^ fp1;
                    if (need == 0) return true;
                    int rem_unt = -1, rem_cnt = 0;
                    for (int ui = 0; ui < min(u_cnt, 12); ++ui) {
                        int ur = u_list[ui];
                        if (ur != g_col_adj[q1][0] && ur != g_col_adj[q1][1] && ur != g_col_adj[q1][2]) { rem_unt = ur; ++rem_cnt; }
                    }
                    if (rem_cnt > 3) continue;
                    int extra_unt = -1;
                    for (int j = 0; j < 3; ++j) {
                        int cr = g_col_adj[q1][j];
                        if (er_row_to_ti[cr] == -1 && !cur_syn.get(cr)) { extra_unt = cr; break; }
                    }
                    int forced_r = (rem_unt != -1) ? rem_unt : extra_unt;
                    if (forced_r != -1) {
                        for (int j = 0; j < 6; ++j) {
                            int q2x = g_row_adj[forced_r][j];
                            if (q2x != q1 && q2x != ban1 && unknown.get(q2x) && !R_mask.get(q2x)) {
                                if ((er_phi_chk[g_col_adj[q2x][0]] ^ er_phi_chk[g_col_adj[q2x][1]] ^ er_phi_chk[g_col_adj[q2x][2]]) == need) return true;
                            }
                        }
                    } else targets[ntarg++] = need;
                }
                if (ntarg == 0) return false;
                for (int k = 0; k < NW; ++k) {
                    uint64_t ebits = unknown.w[k] & ~R_mask.w[k];
                    while (ebits) {
                        int q = (k << 6) + __builtin_ctzll(ebits); ebits &= ebits - 1;
                        if (q == ban1) continue;
                        if (er_row_to_ti[g_col_adj[q][0]] == -1 || er_row_to_ti[g_col_adj[q][1]] == -1 || er_row_to_ti[g_col_adj[q][2]] == -1) continue;
                        uint64_t fp = er_phi_chk[g_col_adj[q][0]] ^ er_phi_chk[g_col_adj[q][1]] ^ er_phi_chk[g_col_adj[q][2]];
                        for (int ti = 0; ti < ntarg; ++ti) if (fp == targets[ti]) return true;
                    }
                }
                return false;
            }
            uint64_t fps0[256]; int n0 = 0;
            for (int k = 0; k < NW; ++k) {
                uint64_t ebits = unknown.w[k] & ~R_mask.w[k];
                while (ebits) {
                    int q = (k << 6) + __builtin_ctzll(ebits); ebits &= ebits - 1;
                    if (q == ban1) continue;
                    int c0 = g_col_adj[q][0], c1 = g_col_adj[q][1], c2 = g_col_adj[q][2];
                    int ucnt = (er_row_to_ti[c0] == -1) + (er_row_to_ti[c1] == -1) + (er_row_to_ti[c2] == -1);
                    if (ucnt >= 2) continue;
                    if (ucnt == 0) {
                        uint64_t fp = er_phi_chk[c0] ^ er_phi_chk[c1] ^ er_phi_chk[c2];
                        if (fp == target_fp) return true;
                        if (n0 < 256) fps0[n0++] = fp; else return true;
                    } else {
                        int ur = (er_row_to_ti[c0] == -1) ? c0 : ((er_row_to_ti[c1] == -1) ? c1 : c2);
                        uint64_t need = target_fp ^ (er_phi_chk[c0] ^ er_phi_chk[c1] ^ er_phi_chk[c2]);
                        for (int j = 0; j < 6; ++j) {
                            int q2x = g_row_adj[ur][j];
                            if (q2x > q && q2x != ban1 && unknown.get(q2x) && !R_mask.get(q2x)) {
                                int d0 = g_col_adj[q2x][0], d1 = g_col_adj[q2x][1], d2 = g_col_adj[q2x][2];
                                if (((er_row_to_ti[d0] == -1) + (er_row_to_ti[d1] == -1) + (er_row_to_ti[d2] == -1)) == 1) {
                                    if ((er_phi_chk[d0] ^ er_phi_chk[d1] ^ er_phi_chk[d2]) == need) return true;
                                }
                            }
                        }
                    }
                }
            }
            if (n0 >= 2) {
                uint64_t ht[512]; uint8_t used[512]{};
                for (int i = 0; i < n0; ++i) {
                    uint64_t target = target_fp ^ fps0[i];
                    uint32_t h = (uint32_t)((target ^ (target >> 32)) * 0x9e3779b97f4a7c15ULL >> 55);
                    while (used[h]) { if (ht[h] == target) return true; h = (h + 1) & 511; }
                    uint64_t v = fps0[i];
                    uint32_t h2 = (uint32_t)((v ^ (v >> 32)) * 0x9e3779b97f4a7c15ULL >> 55);
                    while (used[h2]) h2 = (h2 + 1) & 511;
                    used[h2] = 1; ht[h2] = v;
                }
            }
            return false;
        };

        if (extra == 2) {
            bool ok = test_extra2(fp_syn, unt_unsat, unt_r, -1, syn);
            cleanup();
            if (!ok) { ++er_prunes; return true; }
            return false;
        }

        if (unt_unsat > 0) {
            int r0 = unt_r[0];
            for (int k = 0; k < 6; ++k) {
                int q1 = g_row_adj[r0][k];
                if (!unknown.get(q1) || R_mask.get(q1)) continue;
                uint64_t fp1 = er_phi_chk[g_col_adj[q1][0]] ^ er_phi_chk[g_col_adj[q1][1]] ^ er_phi_chk[g_col_adj[q1][2]];
                VecM syn1 = syn; syn1.xor_with(g_hz_cols[q1]);
                int u2[12], nu2 = 0;
                for (int kk = 0; kk < MW; ++kk) {
                    uint64_t w = syn1.w[kk];
                    while (w) { int r = (kk << 6) + __builtin_ctzll(w); w &= w - 1; if (er_row_to_ti[r] == -1 && nu2 < 12) u2[nu2++] = r; }
                }
                if (nu2 <= 6 && test_extra2(fp_syn ^ fp1, nu2, u2, q1, syn1)) { cleanup(); return false; }
            }
            cleanup(); ++er_prunes; return true;
        }

        uint64_t fps0[64]; int n0 = 0;
        int ur1_u1[256], nu1 = 0; uint64_t fp_u1[256];
        for (int k = 0; k < NW; ++k) {
            uint64_t ebits = unknown.w[k] & ~R_mask.w[k];
            while (ebits) {
                int q = (k << 6) + __builtin_ctzll(ebits); ebits &= ebits - 1;
                int c0 = g_col_adj[q][0], c1 = g_col_adj[q][1], c2 = g_col_adj[q][2];
                int ucnt = (er_row_to_ti[c0] == -1) + (er_row_to_ti[c1] == -1) + (er_row_to_ti[c2] == -1);
                if (ucnt == 3) continue;
                uint64_t fp = er_phi_chk[c0] ^ er_phi_chk[c1] ^ er_phi_chk[c2];
                if (ucnt == 0) {
                    if (fp == fp_syn) { cleanup(); return false; }
                    if (n0 < 64) fps0[n0++] = fp; else { cleanup(); return false; }
                } else if (ucnt == 1) {
                    int ur = (er_row_to_ti[c0] == -1) ? c0 : ((er_row_to_ti[c1] == -1) ? c1 : c2);
                    if (nu1 < 256) { ur1_u1[nu1] = ur; fp_u1[nu1] = fp; ++nu1; }
                    else { cleanup(); return false; }
                } else {
                    int uA = (er_row_to_ti[c0] != -1) ? c1 : c0;
                    int uB = (er_row_to_ti[c2] != -1) ? c1 : c2;
                    uint64_t need1 = fp_syn ^ fp;
                    for (int ia = 0; ia < 6; ++ia) {
                        int q2x = g_row_adj[uA][ia];
                        if (q2x == q || !unknown.get(q2x) || R_mask.get(q2x)) continue;
                        int d0 = g_col_adj[q2x][0], d1 = g_col_adj[q2x][1], d2 = g_col_adj[q2x][2];
                        if ((er_row_to_ti[d0] == -1) + (er_row_to_ti[d1] == -1) + (er_row_to_ti[d2] == -1) >= 3) continue;
                        uint64_t need2 = need1 ^ (er_phi_chk[d0] ^ er_phi_chk[d1] ^ er_phi_chk[d2]);
                        for (int ib = 0; ib < 6; ++ib) {
                            int q3x = g_row_adj[uB][ib];
                            if (q3x == q || q3x == q2x || !unknown.get(q3x) || R_mask.get(q3x)) continue;
                            int e0 = g_col_adj[q3x][0], e1 = g_col_adj[q3x][1], e2 = g_col_adj[q3x][2];
                            if ((er_row_to_ti[e0] == -1) + (er_row_to_ti[e1] == -1) + (er_row_to_ti[e2] == -1) >= 3) continue;
                            if ((er_phi_chk[e0] ^ er_phi_chk[e1] ^ er_phi_chk[e2]) == need2) { cleanup(); return false; }
                        }
                    }
                }
            }
        }
        uint64_t ht[128]; uint8_t used[128]{};
        for (int i = 0; i < n0; ++i) {
            uint64_t v = fps0[i];
            uint32_t h = (uint32_t)((v ^ (v >> 32)) * 0x9e3779b97f4a7c15ULL >> 57);
            while (used[h]) h = (h + 1) & 127;
            used[h] = 1; ht[h] = v;
        }
        for (int i = 0; i < n0; ++i) {
            uint64_t t2 = fp_syn ^ fps0[i];
            uint32_t h2 = (uint32_t)((t2 ^ (t2 >> 32)) * 0x9e3779b97f4a7c15ULL >> 57);
            while (used[h2]) { if (ht[h2] == t2) { cleanup(); return false; } h2 = (h2 + 1) & 127; }
            for (int j = i + 1; j < n0; ++j) {
                uint64_t t3 = t2 ^ fps0[j];
                uint32_t h3 = (uint32_t)((t3 ^ (t3 >> 32)) * 0x9e3779b97f4a7c15ULL >> 57);
                while (used[h3]) { if (ht[h3] == t3) { cleanup(); return false; } h3 = (h3 + 1) & 127; }
            }
        }
        for (int i = 0; i < nu1; ++i) {
            int ur = ur1_u1[i];
            for (int j = i + 1; j < nu1; ++j) {
                if (ur1_u1[j] != ur) continue;
                uint64_t need = fp_syn ^ fp_u1[i] ^ fp_u1[j];
                if (need == 0) { cleanup(); return false; }
                uint32_t h = (uint32_t)((need ^ (need >> 32)) * 0x9e3779b97f4a7c15ULL >> 57);
                while (used[h]) { if (ht[h] == need) { cleanup(); return false; } h = (h + 1) & 127; }
            }
        }
        cleanup();
        ++er_prunes;
        return true;
    }

    int check_and_mrv(int& out_best_r) {
        if (s_cnt == 0) {
            if (sig_k(known1) != 0) {
                witness = known1; has_witness = true;
                if (found_flag) found_flag->store(true);
                return 1;
            }
            if (w_cur >= 1) return -1;
        }
        int rem = w_lim - w_cur;
        if (rem <= 0 || s_cnt > 3 * rem) return -1;
        if (rem == 1) {
            if (s_cnt == 3) {
                int q = lookup_col(syn);
                if (q >= 0 && unknown.get(q)) {
                    VecN v = known1; v.set(q);
                    if (sig_k(v)) { witness = v; has_witness = true; if (found_flag) found_flag->store(true); return 1; }
                }
            }
            return -1;
        }
        bool L_has_unk = false;
        for (int k = 0; k < 8; ++k) if (unknown.w[k]) { L_has_unk = true; break; }
        if (!L_has_unk && (unknown.w[8] & ((1ULL << 28) - 1))) L_has_unk = true;
        if (!L_has_unk) {
            VecN wit;
            if (solve_R_exact(syn, known1, unknown, w_cur, w_lim, &wit)) {
                witness = wit; has_witness = true;
                if (found_flag) found_flag->store(true);
                return 1;
            }
            return -1;
        }

        int unsat[64], nu_chk = 0, best_r = -1, best_u = 99, best_bfs = 999999;
        for (int k = 0; k < MW; ++k) {
            uint64_t w = syn.w[k];
            while (w) {
                int r = (k << 6) + __builtin_ctzll(w); w &= w - 1;
                if (unk_cnt[r] < best_u || (unk_cnt[r] == best_u && g_bfs_rank[r] < best_bfs)) {
                    best_u = unk_cnt[r]; best_r = r; best_bfs = g_bfs_rank[r];
                }
                if (nu_chk < 64) unsat[nu_chk++] = r;
            }
        }
        out_best_r = best_r;

        VecN R_mask; R_mask.clear();
        int R_cols[140], nR = 0, disj = 0;
        for (int tu = 2; tu <= 6; ++tu) {
            for (int idx = 0; idx < nu_chk; ++idx) {
                int r = unsat[idx]; if (unk_cnt[r] != tu) continue;
                bool clash = false;
                for (int k = 0; k < 6; ++k) { int q = g_row_adj[r][k]; if (unknown.get(q) && R_mask.get(q)) { clash = true; break; } }
                if (!clash) {
                    ++disj;
                    if (disj > rem) return -1;
                    for (int k = 0; k < 6; ++k) {
                        int q = g_row_adj[r][k];
                        if (unknown.get(q)) { R_mask.set(q); if (nR < 135) R_cols[nR++] = q; }
                    }
                }
            }
        }

        if ((rem - disj == 3 || rem - disj == 4) && nu_chk <= 36) {
            MISCtx mis; mis.best = disj; mis.best_mask = 0;
            for (int i = 0; i < nu_chk; ++i) mis.adj[i] = 0;
            for (int i = 0; i < nu_chk; ++i) {
                int r1 = unsat[i];
                for (int j = i + 1; j < nu_chk; ++j) {
                    int r2 = unsat[j]; bool share = false;
                    for (int a = 0; a < 6; ++a) {
                        int q = g_row_adj[r1][a]; if (!unknown.get(q)) continue;
                        for (int b = 0; b < 6; ++b) if (g_row_adj[r2][b] == q) { share = true; break; }
                        if (share) break;
                    }
                    if (share) { mis.adj[i] |= (1ULL << j); mis.adj[j] |= (1ULL << i); }
                }
            }
            mis.search((1ULL << nu_chk) - 1, 0, 0);
            if (mis.best > disj) {
                disj = mis.best;
                if (disj > rem) return -1;
                R_mask.clear(); nR = 0;
                uint64_t m = mis.best_mask;
                while (m) {
                    int i = __builtin_ctzll(m); m &= m - 1; int r = unsat[i];
                    for (int k = 0; k < 6; ++k) { int q = g_row_adj[r][k]; if (unknown.get(q)) { R_mask.set(q); if (nR < 135) R_cols[nR++] = q; } }
                }
            }
        }

        int extra = rem - disj;
        if (use_erasure && extra <= 3 && nR <= 128) {
            if (cercelescu_erasure_prunes(extra, R_mask, R_cols, nR)) return -1;
        }
        return 0;
    }

    inline void sort_unks(int* unks, int nu) const {
        int sc[6];
        for (int i = 0; i < nu; ++i) {
            int q = unks[i];
            sc[i] = syn.get(g_col_adj[q][0]) + syn.get(g_col_adj[q][1]) + syn.get(g_col_adj[q][2]);
        }
        for (int i = 0; i < nu; ++i)
            for (int j = i + 1; j < nu; ++j)
                if (sc[j] > sc[i] || (sc[j] == sc[i] && unks[j] < unks[i])) { swap(sc[i], sc[j]); swap(unks[i], unks[j]); }
    }

    void dfs() {
        if (found_flag && found_flag->load(memory_order_relaxed)) return;
        ++nodes;
        int best_r = -1;
        int rc = check_and_mrv(best_r);
        if (rc != 0 || best_r == -1) return;
        int unks[6], nu = 0;
        for (int k = 0; k < 6; ++k) { int q = g_row_adj[best_r][k]; if (unknown.get(q)) unks[nu++] = q; }
        sort_unks(unks, nu);
        size_t outer = save_ckpt();
        for (int i = 0; i < nu; ++i) {
            size_t inner = save_ckpt(); prop_head = prop_tail = 0;
            if (set_var(unks[i], 1) && propagate()) { dfs(); if (has_witness) { rollback(outer); return; } }
            rollback(inner);
            if (i + 1 < nu) { prop_head = prop_tail = 0; if (!set_var(unks[i], 0) || !propagate()) break; }
        }
        rollback(outer);
    }

    struct TaskSnap { int q2; int w_est; vector<pair<int, uint8_t>> assigns; };
    void collect_tasks(int depth, int max_depth, vector<pair<int, uint8_t>>& path, vector<TaskSnap>& out) {
        if (found_flag && found_flag->load(memory_order_relaxed)) return;
        int best_r = -1;
        int rc = check_and_mrv(best_r);
        if (rc != 0 || best_r == -1) return;
        if (depth >= max_depth) { out.push_back({q2, w_cur, path}); return; }
        int unks[6], nu = 0;
        for (int k = 0; k < 6; ++k) { int q = g_row_adj[best_r][k]; if (unknown.get(q)) unks[nu++] = q; }
        sort_unks(unks, nu);
        size_t outer = save_ckpt(), psz = path.size();
        for (int i = 0; i < nu; ++i) {
            size_t inner = save_ckpt(); prop_head = prop_tail = 0;
            if (set_var(unks[i], 1) && propagate()) {
                path.push_back({unks[i], 1});
                collect_tasks(depth + 1, max_depth, path, out);
                path.pop_back();
                if (has_witness) { rollback(outer); return; }
            }
            rollback(inner);
            if (i + 1 < nu) {
                prop_head = prop_tail = 0;
                if (!set_var(unks[i], 0) || !propagate()) break;
                path.push_back({unks[i], 0});
            }
        }
        path.resize(psz);
        rollback(outer);
    }
};

static bool check_vL_zero(int w_lim, VecN* out_wit) {
    if (w_lim < g_blocks[0].min_nz_wt) return false;
    vector<int> cands[3];
    for (int c = 0; c < 3; ++c)
        for (int m = 0; m < 4096; ++m) if (g_blocks[c].ker_wt[m] <= w_lim) cands[c].push_back(m);
    for (int m0 : cands[0]) {
        int w0 = g_blocks[0].ker_wt[m0];
        for (int m1 : cands[1]) {
            int w01 = w0 + g_blocks[1].ker_wt[m1];
            if (w01 > w_lim) continue;
            for (int m2 : cands[2]) {
                int tot = w01 + g_blocks[2].ker_wt[m2];
                if (tot > 0 && tot <= w_lim && (g_blocks[0].ker_sig[m0] ^ g_blocks[1].ker_sig[m1] ^ g_blocks[2].ker_sig[m2]) != 0) {
                    if (out_wit) {
                        VecN v = g_blocks[0].ker[m0];
                        v.xor_with(g_blocks[1].ker[m1]);
                        v.xor_with(g_blocks[2].ker[m2]);
                        *out_wit = v;
                    }
                    return true;
                }
            }
        }
    }
    return false;
}

int main(int argc, char** argv) {
    string hx_path = "BB_1080_4_34to48_Hx.txt";
    string hz_path = "BB_1080_4_34to48_Hz.txt";
    string tr_dir = "";
    int max_w = 30;
    int split_depth = 6;
    bool use_erasure = true;

    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--hx" && i + 1 < argc) hx_path = argv[++i];
        else if (a == "--hz" && i + 1 < argc) hz_path = argv[++i];
        else if (a == "--max-w" && i + 1 < argc) max_w = atoi(argv[++i]);
        else if (a == "--split-depth" && i + 1 < argc) split_depth = atoi(argv[++i]);
        else if (a == "--no-erasure") use_erasure = false;
        else if (a == "--transcript-dir" && i + 1 < argc) tr_dir = argv[++i];
        else { cerr << "Unknown arg: " << a << "\n"; return 2; }
    }

    mt19937_64 rng(0x123456789abcdefULL);
    for (int r = 0; r < M; ++r) g_rand_row_hash[r] = rng();

    auto hx = load_mat(hx_path);
    auto hz = load_mat(hz_path);
    if ((int)hz.size() != M) { cerr << "Expected 540 rows in Hz\n"; return 2; }

    // Verify CSS orthogonality, odd column weights in Hz, and ranks
    for (int r = 0; r < M; ++r) {
        g_hz_rows[r] = hz[r];
        int idx = 0;
        for (int c = 0; c < N; ++c) {
            if (hz[r].get(c)) {
                g_hz_cols[c].set(r);
                if (idx >= 6) { cerr << "Row weight > 6 in Hz\n"; return 2; }
                g_row_adj[r][idx++] = c;
            }
        }
        if (idx != 6) { cerr << "Row weight != 6 in Hz\n"; return 2; }
    }
    for (int c = 0; c < N; ++c) {
        int idx = 0;
        for (int r = 0; r < M; ++r) if (hz[r].get(c)) {
            if (idx >= 3) { cerr << "Col weight > 3 in Hz\n"; return 2; }
            g_col_adj[c][idx++] = r;
        }
        if (idx != 3) { cerr << "Col weight != 3 in Hz\n"; return 2; }
    }
    for (size_t rx = 0; rx < hx.size(); ++rx) {
        for (int rz = 0; rz < M; ++rz) {
            if (hx[rx].dot(hz[rz]) != 0) { cerr << "CSS orthogonality failed!\n"; return 2; }
        }
    }

    auto bx = gf2_rref(hx);
    auto bz = gf2_rref(hz);
    auto ker_hx = nullspace(hx);
    g_lz_basis.clear();
    auto bz_ext = bz;
    for (auto v : ker_hx) {
        VecN w = v;
        for (auto& [p, pv] : bz_ext) if (w.get(p)) w.xor_with(pv);
        int hb = w.highest_bit();
        if (hb >= 0) { bz_ext.push_back({hb, w}); g_lz_basis.push_back(v); }
    }
    g_k = (int)g_lz_basis.size();
    assert(g_k >= 1 && g_k <= 64);

    VecN ones; for (int c = 0; c < N; ++c) ones.set(c);
    bool ones_hx = in_span(ones, bx);
    bool ones_hz = in_span(ones, bz);

    // Check X<->Z duality permutation on full code (when rank(Hx)==538)
    bool dual_ok = true;
    for (int i = 0; i < 18 && dual_ok; ++i) {
        for (int j = 0; j < 30 && dual_ok; ++j) {
            int r = i * 30 + j;
            VecN img; img.clear();
            for (int c = 0; c < N; ++c) {
                if (hx[r].get(c)) {
                    int ci = (c % HALF) / 30, cj = (c % HALF) % 30;
                    int ni = (18 - ci) % 18, nj = (30 - cj) % 30;
                    int nblk = (c < HALF) ? HALF : 0;
                    img.set(nblk + ni * 30 + nj);
                }
            }
            if (!in_span(img, bz)) dual_ok = false;
        }
    }

    for (int a = 0; a < HALF; ++a) {
        int ai = a / 30, aj = a % 30;
        for (int b = 0; b < HALF; ++b) {
            int bi = b / 30, bj = b % 30;
            g_shift_add[a][b] = ((ai + bi) % 18) * 30 + ((aj + bj) % 30);
            g_shift_sub[a][b] = ((bi - ai + 18) % 18) * 30 + ((bj - aj + 30) % 30);
        }
    }
    fill(g_bfs_rank, g_bfs_rank + M, 999999);
    queue<int> bfsq;
    for (int i = 0; i < 3; ++i) { g_bfs_rank[g_col_adj[0][i]] = i; bfsq.push(g_col_adj[0][i]); }
    int rk = 3;
    while (!bfsq.empty()) {
        int r = bfsq.front(); bfsq.pop();
        for (int k = 0; k < 6; ++k) {
            int q = g_row_adj[r][k];
            for (int i = 0; i < 3; ++i) {
                int nr = g_col_adj[q][i];
                if (g_bfs_rank[nr] == 999999) { g_bfs_rank[nr] = rk++; bfsq.push(nr); }
            }
        }
    }
    init_col_ht();
    init_blocks();

    cout << "PC-090091 Solver: rank(Hx)=" << bx.size() << " rank(Hz)=" << bz.size() << " k=" << g_k
         << " ones_in_Hx=" << ones_hx << " ones_in_Hz=" << ones_hz << " dual_XZ=" << dual_ok
         << " kerAT_block_min=" << g_blocks[0].min_nz_wt
         << " erasure=" << use_erasure << " split_depth=" << split_depth << endl;

    vector<int> valid_q2;
    for (int q2 = 1; q2 < HALF; ++q2) if (g_shift_sub[q2][0] >= q2) valid_q2.push_back(q2);

    if (!tr_dir.empty()) filesystem::create_directories(tr_dir);

    for (int W = 2; W <= max_w; W += 2) {
        double t0 = omp_get_wtime();
        VecN global_wit; bool has_global_wit = false; int wit_q2 = -2;

        if (check_vL_zero(W, &global_wit)) { has_global_wit = true; wit_q2 = -1; }
        if (!has_global_wit) {
            VecN unknown, known1; unknown.clear(); for (int q = HALF; q < N; ++q) unknown.set(q);
            known1.clear(); known1.set(0);
            if (solve_R_exact(g_hz_cols[0], known1, unknown, 1, W, &global_wit)) { has_global_wit = true; wit_q2 = 0; }
        }

        atomic<bool> found(has_global_wit);
        uint64_t q2_nodes[HALF]{}, q2_ec[HALF]{}, q2_ep[HALF]{};
        vector<Solver::TaskSnap> tasks;

        if (!has_global_wit) {
            #pragma omp parallel
            {
                Solver* sp = new Solver();
                Solver& s = *sp; s.w_lim = W; s.use_erasure = use_erasure; s.found_flag = &found;
                vector<Solver::TaskSnap> local_tasks; vector<pair<int, uint8_t>> path;
                uint64_t ln[HALF]{}, lec[HALF]{}, lep[HALF]{};
                #pragma omp for schedule(dynamic, 1)
                for (int idx = 0; idx < (int)valid_q2.size(); ++idx) {
                    if (found.load(memory_order_relaxed)) continue;
                    int q2 = valid_q2[idx];
                    s.init_root(q2); s.prop_head = s.prop_tail = 0;
                    bool ok = true;
                    for (int t = 1; t < q2; ++t) if (!s.set_var(t, 0)) { ok = false; break; }
                    if (ok && s.set_var(0, 1) && s.set_var(q2, 1) && s.propagate()) {
                        path.clear(); s.collect_tasks(0, split_depth, path, local_tasks);
                    }
                    ln[q2] += s.nodes; lec[q2] += s.er_calls; lep[q2] += s.er_prunes;
                    s.nodes = s.er_calls = s.er_prunes = 0;
                    if (s.has_witness) {
                        #pragma omp critical
                        { if (!has_global_wit) { has_global_wit = true; global_wit = s.witness; wit_q2 = q2; } }
                    }
                }
                #pragma omp critical
                {
                    tasks.insert(tasks.end(), local_tasks.begin(), local_tasks.end());
                    for (int q2 : valid_q2) { q2_nodes[q2] += ln[q2]; q2_ec[q2] += lec[q2]; q2_ep[q2] += lep[q2]; }
                }
                delete sp;
            }
        }

        if (!has_global_wit) {
            sort(tasks.begin(), tasks.end(), [](const auto& a, const auto& b) {
                if (a.w_est != b.w_est) return a.w_est < b.w_est;
                if (a.q2 != b.q2) return a.q2 < b.q2;
                return a.assigns < b.assigns;
            });
            #pragma omp parallel
            {
                Solver* sp = new Solver();
                Solver& s = *sp; s.w_lim = W; s.use_erasure = use_erasure; s.found_flag = &found;
                int last_q2 = -1;
                uint64_t ln[HALF]{}, lec[HALF]{}, lep[HALF]{};
                #pragma omp for schedule(dynamic, 1)
                for (int ti = 0; ti < (int)tasks.size(); ++ti) {
                    if (found.load(memory_order_relaxed)) continue;
                    const auto& tk = tasks[ti];
                    if (tk.q2 != last_q2) { s.init_root(tk.q2); last_q2 = tk.q2; }
                    size_t ck = s.save_ckpt(); s.prop_head = s.prop_tail = 0;
                    bool ok = true;
                    for (int t = 1; t < tk.q2; ++t) if (!s.set_var(t, 0)) { ok = false; break; }
                    if (ok) ok = s.set_var(0, 1) && s.set_var(tk.q2, 1) && s.propagate();
                    if (ok) for (auto [aq, aval] : tk.assigns) {
                        s.prop_head = s.prop_tail = 0;
                        if (!s.set_var(aq, aval) || !s.propagate()) { ok = false; break; }
                    }
                    s.nodes = s.er_calls = s.er_prunes = 0;
                    if (ok) s.dfs();
                    ln[tk.q2] += s.nodes; lec[tk.q2] += s.er_calls; lep[tk.q2] += s.er_prunes;
                    s.rollback(ck);
                    if (s.has_witness) {
                        #pragma omp critical
                        { if (!has_global_wit) { has_global_wit = true; global_wit = s.witness; wit_q2 = tk.q2; } }
                    }
                }
                #pragma omp critical
                {
                    for (int q2 : valid_q2) { q2_nodes[q2] += ln[q2]; q2_ec[q2] += lec[q2]; q2_ep[q2] += lep[q2]; }
                }
                delete sp;
            }
        }

        uint64_t tot_nodes = 0, tot_ec = 0, tot_ep = 0;
        for (int q2 : valid_q2) { tot_nodes += q2_nodes[q2]; tot_ec += q2_ec[q2]; tot_ep += q2_ep[q2]; }
        double dt = omp_get_wtime() - t0;

        cout << "W=" << setw(2) << W << " tasks=" << setw(6) << tasks.size()
             << " nodes=" << setw(12) << tot_nodes
             << " er=" << tot_ec << "/" << tot_ep
             << " time=" << fixed << setprecision(3) << dt << "s"
             << " status=" << (has_global_wit ? "WITNESS" : "EMPTY") << endl;

        if (!tr_dir.empty()) {
            ofstream tout(tr_dir + "/tr_X_W" + to_string(W) + ".txt");
            tout << "# PC-090091 BB_1080_4_34to48 exact search transcript\n";
            tout << "W " << W << "\n";
            tout << "sector X\n";
            tout << "erasure " << (use_erasure ? 1 : 0) << "\n";
            tout << "split_depth " << split_depth << "\n";
            tout << "valid_q2_count " << valid_q2.size() << "\n";
            tout << "tasks " << tasks.size() << "\n";
            tout << "total_nodes " << tot_nodes << "\n";
            tout << "total_er_calls " << tot_ec << "\n";
            tout << "total_er_prunes " << tot_ep << "\n";
            tout << "status " << (has_global_wit ? "WITNESS" : "EMPTY") << "\n";
            if (has_global_wit) {
                tout << "witness_q2 " << wit_q2 << "\n";
                tout << "witness_weight " << global_wit.popcnt() << "\n";
                tout << "witness_support";
                for (int c = 0; c < N; ++c) if (global_wit.get(c)) tout << " " << c;
                tout << "\n";
            } else {
                for (int q2 : valid_q2) {
                    tout << "q2 " << q2 << " " << q2_nodes[q2] << " " << q2_ec[q2] << " " << q2_ep[q2] << "\n";
                }
            }
        }

        if (has_global_wit) {
            cout << "WITNESS_FOUND W=" << W << " q2=" << wit_q2 << " wt=" << global_wit.popcnt() << " support:";
            for (int c = 0; c < N; ++c) if (global_wit.get(c)) cout << " " << c;
            cout << endl;
            break;
        }
    }
    return 0;
}
