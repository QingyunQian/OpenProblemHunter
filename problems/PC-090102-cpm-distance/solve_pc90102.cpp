#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static constexpr int P = 37;
static constexpr int L = 20;
static constexpr int J = 5;
static constexpr int N = L * P; // 740
static constexpr uint64_t MASK37 = (1ULL << P) - 1;
static constexpr uint32_t MASK20 = (1U << L) - 1;

uint8_t q_chk[N][J];
uint64_t q_bit[N][J];
uint16_t chk_q[J][P][L];
uint32_t sb_tbl[J][J][P];

struct PairLUT {
    uint32_t c0[256], c1[256], c2[256], c3[256], c4[32];
};
alignas(64) PairLUT plut[J][J];

static inline uint64_t rotr37(uint64_t x, int s) {
    // Valid for all s in [0, 36]: 37 - s in [1, 37] < 64
    return ((x >> s) | (x << (P - s))) & MASK37;
}

static inline uint32_t get_hit_mask(int i, int a, int k, uint64_t Uk) {
    uint64_t r = rotr37(Uk, a);
    const auto& t = plut[i][k];
    return t.c0[r & 255] | t.c1[(r >> 8) & 255] | t.c2[(r >> 16) & 255]
         | t.c3[(r >> 24) & 255] | t.c4[r >> 32];
}

int E_mat[J][L], D_mat[J][L];

void read_cpm(const string& path) {
    ifstream fin(path);
    if (!fin) { cerr << "Cannot open " << path << endl; exit(1); }
    string line;
    getline(fin, line);
    if (line.rfind("CPM_CSS_V1", 0) != 0) { cerr << "Bad header: " << line << endl; exit(1); }
    getline(fin, line);
    for (int i = 0; i < J; ++i)
        for (int j = 0; j < L; ++j)
            if (!(fin >> E_mat[i][j])) { cerr << "Short E" << endl; exit(1); }
    for (int i = 0; i < J; ++i)
        for (int j = 0; j < L; ++j)
            if (!(fin >> D_mat[i][j])) { cerr << "Short D" << endl; exit(1); }
}

void init_tables(const int mat[J][L]) {
    // Verify no 4-cycles (all 20 pairwise shift differences distinct for every row pair)
    for (int i = 0; i < J; ++i) {
        for (int k = i + 1; k < J; ++k) {
            bool seen[P]{};
            for (int j = 0; j < L; ++j) {
                int d = (mat[k][j] - mat[i][j]) % P;
                if (d < 0) d += P;
                if (seen[d]) { cerr << "4-cycle detected in rows " << i << "," << k << "!" << endl; exit(1); }
                seen[d] = true;
            }
        }
    }
    for (int j = 0; j < L; ++j) {
        for (int b = 0; b < P; ++b) {
            int q = j * P + b;
            for (int i = 0; i < J; ++i) {
                int a = (b + mat[i][j]) % P;
                if (a < 0) a += P;
                q_chk[q][i] = (uint8_t)a;
                q_bit[q][i] = 1ULL << a;
                chk_q[i][a][j] = (uint16_t)q;
            }
        }
    }
    memset(plut, 0, sizeof(plut));
    memset(sb_tbl, 0, sizeof(sb_tbl));
    for (int i = 0; i < J; ++i) {
        for (int k = 0; k < J; ++k) {
            if (i == k) continue;
            for (int j = 0; j < L; ++j) {
                int d = (mat[k][j] - mat[i][j]) % P;
                if (d < 0) d += P;
                sb_tbl[i][k][d] |= (1U << j);
            }
            for (int c = 0; c < 256; ++c) {
                uint32_t m0 = 0, m1 = 0, m2 = 0, m3 = 0;
                for (int t = 0; t < 8; ++t) {
                    if ((c >> t) & 1) {
                        m0 |= sb_tbl[i][k][t];
                        m1 |= sb_tbl[i][k][8 + t];
                        m2 |= sb_tbl[i][k][16 + t];
                        m3 |= sb_tbl[i][k][24 + t];
                    }
                }
                plut[i][k].c0[c] = m0;
                plut[i][k].c1[c] = m1;
                plut[i][k].c2[c] = m2;
                plut[i][k].c3[c] = m3;
            }
            for (int c = 0; c < 32; ++c) {
                uint32_t m4 = 0;
                for (int t = 0; t < 5; ++t)
                    if ((c >> t) & 1) m4 |= sb_tbl[i][k][32 + t];
                plut[i][k].c4[c] = m4;
            }
        }
    }
}

struct Forb {
    uint64_t w[12]{};
    inline bool is_forb(int q) const { return (w[q >> 6] >> (q & 63)) & 1ULL; }
    inline void set_forb(int q) { w[q >> 6] |= (1ULL << (q & 63)); }
    inline void clr_forb(int q) { w[q >> 6] &= ~(1ULL << (q & 63)); }
};

struct SubSolver {
    uint16_t vq[64];
    uint64_t touched[J];
    uint64_t inc[J][P];
    uint64_t sub_nodes = 0;
    uint64_t hits = 0;
    vector<int>* path_ptr = nullptr;
    vector<vector<int>>* witnesses_ptr = nullptr;

    void record_hit() {
        hits++;
        if (witnesses_ptr && path_ptr && witnesses_ptr->size() < 8) {
            witnesses_ptr->push_back(*path_ptr);
        }
    }

    void rec(int r, uint64_t U[J], uint64_t active, int zmask) {
        size_t saved_len = path_ptr ? path_ptr->size() : 0;
    tail_loop:
        sub_nodes++;
        int u[J], utot = 0, new_z = 0;
        for (int i = 0; i < J; ++i) {
            u[i] = __builtin_popcountll(U[i]);
            if (u[i] > r) { if (path_ptr) path_ptr->resize(saved_len); return; }
            if (u[i] == r) new_z |= (1 << i);
            utot += u[i];
        }
        if (utot == 0) { record_hit(); if (path_ptr) path_ptr->resize(saved_len); return; }
        if (r == 0) { if (path_ptr) path_ptr->resize(saved_len); return; }

        int added_z = new_z & ~zmask;
        if (added_z) {
            zmask = new_z;
            int az = added_z;
            while (az) {
                int k = __builtin_ctz(az); az &= az - 1;
                uint64_t hit_k = 0;
                uint64_t m = U[k];
                while (m) {
                    int a = __builtin_ctzll(m); m &= m - 1;
                    if (!(touched[k] & (1ULL << a))) { if (path_ptr) path_ptr->resize(saved_len); return; }
                    uint64_t cm = inc[k][a] & active;
                    if (!cm) { if (path_ptr) path_ptr->resize(saved_len); return; }
                    hit_k |= cm;
                }
                active &= hit_k;
            }
        }
        if (__builtin_popcountll(active) < r) { if (path_ptr) path_ptr->resize(saved_len); return; }

        if (r == 1) {
            if (utot != 5) { if (path_ptr) path_ptr->resize(saved_len); return; }
            uint64_t cm = active;
            for (int i = 0; i < J; ++i) {
                int a = __builtin_ctzll(U[i]);
                if (!(touched[i] & (1ULL << a))) { if (path_ptr) path_ptr->resize(saved_len); return; }
                cm &= inc[i][a];
                if (!cm) { if (path_ptr) path_ptr->resize(saved_len); return; }
            }
            while (cm) {
                int idx = __builtin_ctzll(cm); cm &= cm - 1;
                if (path_ptr) path_ptr->push_back(vq[idx]);
                record_hit();
                if (path_ptr) path_ptr->pop_back();
            }
            if (path_ptr) path_ptr->resize(saved_len);
            return;
        }

        int best_cnt = 999;
        uint64_t best_cm = 0;
        int forced_idx = -1;
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i < J; ++i) {
                bool in_z = (zmask & (1 << i)) != 0;
                if ((pass == 0 && in_z) || (pass == 1 && !in_z)) continue;
                uint64_t m = U[i];
                while (m) {
                    int a = __builtin_ctzll(m); m &= m - 1;
                    if (!(touched[i] & (1ULL << a))) { if (path_ptr) path_ptr->resize(saved_len); return; }
                    uint64_t cm = inc[i][a] & active;
                    if (!cm) { if (path_ptr) path_ptr->resize(saved_len); return; }
                    if ((cm & (cm - 1)) == 0) {
                        forced_idx = __builtin_ctzll(cm);
                        goto apply_forced;
                    }
                    int cnt = __builtin_popcountll(cm);
                    if (cnt < best_cnt) { best_cnt = cnt; best_cm = cm; }
                }
            }
        }
        while (best_cm) {
            int idx = __builtin_ctzll(best_cm); best_cm &= best_cm - 1;
            active &= ~(1ULL << idx);
            int q = vq[idx];
            if (path_ptr) path_ptr->push_back(q);
            uint64_t U2[J], act2 = active;
            for (int k = 0; k < J; ++k) {
                int a = q_chk[q][k];
                U2[k] = U[k] ^ (1ULL << a);
                if (zmask & (1 << k)) act2 &= ~inc[k][a];
            }
            rec(r - 1, U2, act2, zmask);
            if (path_ptr) path_ptr->pop_back();
        }
        if (path_ptr) path_ptr->resize(saved_len);
        return;

    apply_forced:
        {
            int q = vq[forced_idx];
            if (path_ptr) path_ptr->push_back(q);
            active &= ~(1ULL << forced_idx);
            for (int k = 0; k < J; ++k) {
                int a = q_chk[q][k];
                U[k] ^= (1ULL << a);
                if (zmask & (1 << k)) active &= ~inc[k][a];
            }
            r--;
            goto tail_loop;
        }
    }
};

struct Solver {
    uint64_t nodes = 0;
    uint64_t pk = 0;
    uint64_t sub_nodes = 0;
    uint64_t hits = 0;
    uint32_t j_base_mask = MASK20;
    int min_j = 0;
    Forb forb;
    SubSolver sub;
    vector<int> path;
    vector<vector<int>> witnesses;

    Solver() {
        path.reserve(32);
        sub.path_ptr = &path;
        sub.witnesses_ptr = &witnesses;
    }

    inline uint32_t valid_mask(int i, int a, int zmask, const uint64_t U[J]) const {
        uint32_t mask = j_base_mask;
        int zm = zmask & ~(1 << i);
        while (zm) {
            int k = __builtin_ctz(zm); zm &= zm - 1;
            mask &= get_hit_mask(i, a, k, U[k]);
            if (!mask) return 0;
        }
        uint32_t m = mask;
        while (m) {
            int j = __builtin_ctz(m); m &= m - 1;
            if (forb.is_forb(chk_q[i][a][j])) mask ^= (1U << j);
        }
        return mask;
    }

    inline bool has_valid_2(int i, int a, int k0, int k1, const uint64_t U[J]) const {
        uint32_t mask = j_base_mask & get_hit_mask(i, a, k0, U[k0]);
        if (!mask) return false;
        mask &= get_hit_mask(i, a, k1, U[k1]);
        if (!mask) return false;
        while (mask) {
            int j = __builtin_ctz(mask); mask &= mask - 1;
            if (!forb.is_forb(chk_q[i][a][j])) return true;
        }
        return false;
    }

    inline bool has_valid_3(int i, int a, int k0, int k1, int k2, const uint64_t U[J]) const {
        uint32_t mask = j_base_mask & get_hit_mask(i, a, k0, U[k0]);
        if (!mask) return false;
        mask &= get_hit_mask(i, a, k1, U[k1]);
        if (!mask) return false;
        mask &= get_hit_mask(i, a, k2, U[k2]);
        if (!mask) return false;
        while (mask) {
            int j = __builtin_ctz(mask); mask &= mask - 1;
            if (!forb.is_forb(chk_q[i][a][j])) return true;
        }
        return false;
    }

    void dfs(int r, const uint64_t U[J]) {
        nodes++;
        int u[J], utot = 0, zmask = 0, s1mask = 0;
        for (int i = 0; i < J; ++i) {
            u[i] = __builtin_popcountll(U[i]);
            if (u[i] > r) return;
            if (u[i] == r) zmask |= (1 << i);
            else if (u[i] == r - 2) s1mask |= (1 << i);
            utot += u[i];
        }
        if (utot == 0) {
            hits++;
            if (witnesses.size() < 8) witnesses.push_back(path);
            return;
        }
        if (r == 0) return;

        if (r == 1) {
            if (utot != 5) return;
            int a0 = __builtin_ctzll(U[0]);
            uint32_t m = valid_mask(0, a0, 31, U);
            while (m) {
                int j = __builtin_ctz(m); m &= m - 1;
                path.push_back(chk_q[0][a0][j]);
                hits++;
                if (witnesses.size() < 8) witnesses.push_back(path);
                path.pop_back();
            }
            return;
        }

        int nz = __builtin_popcount(zmask);

        if (nz >= 2) {
            if (nz == 2) {
                int k0 = __builtin_ctz(zmask);
                int k1 = __builtin_ctz(zmask ^ (1 << k0));
                int nonz = 31 ^ zmask;
                while (nonz) {
                    int i = __builtin_ctz(nonz); nonz &= nonz - 1;
                    uint64_t m = U[i];
                    while (m) {
                        int a = __builtin_ctzll(m); m &= m - 1;
                        if (!has_valid_2(i, a, k0, k1, U)) return;
                    }
                }
            } else if (nz == 3) {
                int zm = zmask;
                int k0 = __builtin_ctz(zm); zm &= zm - 1;
                int k1 = __builtin_ctz(zm); zm &= zm - 1;
                int k2 = __builtin_ctz(zm);
                int nonz = 31 ^ zmask;
                while (nonz) {
                    int i = __builtin_ctz(nonz); nonz &= nonz - 1;
                    uint64_t m = U[i];
                    while (m) {
                        int a = __builtin_ctzll(m); m &= m - 1;
                        if (!has_valid_3(i, a, k0, k1, k2, U)) return;
                    }
                }
            } else {
                int nonz = 31 ^ zmask;
                while (nonz) {
                    int i = __builtin_ctz(nonz); nonz &= nonz - 1;
                    uint64_t m = U[i];
                    while (m) {
                        int a = __builtin_ctzll(m); m &= m - 1;
                        if (!valid_mask(i, a, zmask, U)) return;
                    }
                }
            }

            int z0 = __builtin_ctz(zmask);
            int nv = 0;
            bool overflow = false;
            uint64_t once[J]{};
            uint64_t m0 = U[z0];
            while (m0) {
                int a = __builtin_ctzll(m0); m0 &= m0 - 1;
                uint32_t vm = valid_mask(z0, a, zmask, U);
                if (!vm) return;
                while (vm) {
                    int j = __builtin_ctz(vm); vm &= vm - 1;
                    int q = chk_q[z0][a][j];
                    if (nv < 64) sub.vq[nv] = (uint16_t)q;
                    else { overflow = true; break; }
                    nv++;
                    for (int k = 0; k < J; ++k) once[k] |= q_bit[q][k];
                }
                if (overflow) break;
            }
            if (!overflow) {
                if (nv < r) return;
                for (int k = 0; k < J; ++k) if ((U[k] & ~once[k]) != 0) return;
                for (int k = 0; k < J; ++k) sub.touched[k] = 0;
                for (int idx = 0; idx < nv; ++idx) {
                    int q = sub.vq[idx];
                    uint64_t bidx = 1ULL << idx;
                    for (int k = 0; k < J; ++k) {
                        int a = q_chk[q][k];
                        uint64_t ba = 1ULL << a;
                        if (!(sub.touched[k] & ba)) { sub.touched[k] |= ba; sub.inc[k][a] = bidx; }
                        else sub.inc[k][a] |= bidx;
                    }
                }
                uint64_t Ucopy[J];
                for (int k = 0; k < J; ++k) Ucopy[k] = U[k];
                uint64_t active = (nv == 64) ? ~0ULL : ((1ULL << nv) - 1);
                uint64_t prev_sn = sub.sub_nodes, prev_h = sub.hits;
                sub.rec(r, Ucopy, active, zmask);
                sub_nodes += (sub.sub_nodes - prev_sn);
                hits += (sub.hits - prev_h);
                return;
            }
        }

        int best_row = -1, best_a = -1, best_cnt = 999;
        uint32_t best_mask = 0;
        if (nz == 0) {
            int min_u = 999, brow = -1;
            for (int i = 0; i < J; ++i) if (u[i] > 0 && u[i] < min_u) { min_u = u[i]; brow = i; }
            uint64_t m = U[brow];
            while (m) {
                int a = __builtin_ctzll(m); m &= m - 1;
                uint32_t vm = 0; int cnt = 0;
                for (int j = min_j; j < L; ++j) {
                    if (!forb.is_forb(chk_q[brow][a][j])) { vm |= (1U << j); cnt++; }
                }
                if (cnt == 0) return;
                if (cnt < best_cnt) {
                    best_cnt = cnt; best_row = brow; best_a = a; best_mask = vm;
                    if (best_cnt == 1) break;
                }
            }
        } else {
            int min_u = 999, brow = -1;
            for (int i = 0; i < J; ++i) if (u[i] > 0 && !(zmask & (1 << i)) && u[i] < min_u) { min_u = u[i]; brow = i; }
            if (brow == -1) brow = __builtin_ctz(zmask);
            uint64_t m = U[brow];
            while (m) {
                int a = __builtin_ctzll(m); m &= m - 1;
                uint32_t vm = valid_mask(brow, a, zmask, U);
                int cnt = __builtin_popcount(vm);
                if (cnt == 0) return;
                if (cnt < best_cnt) {
                    best_cnt = cnt; best_row = brow; best_a = a; best_mask = vm;
                    if (best_cnt == 1) break;
                }
            }
        }

        int zs_mask = zmask | s1mask;
        int n_pre = 0;
        int pr_row[2], pr_a[2];
        uint32_t bh[2][J]{};
        if (best_cnt >= 2 && __builtin_popcount(zs_mask) >= 2) {
            if (u[best_row] >= 2) {
                pr_row[n_pre] = best_row;
                pr_a[n_pre] = __builtin_ctzll(U[best_row] ^ (1ULL << best_a));
                n_pre++;
            }
            for (int i = 0; i < J && n_pre < 2; ++i) {
                if (i == best_row || u[i] == 0 || (zs_mask & (1 << i))) continue;
                uint64_t m = U[i];
                while (m && n_pre < 2) {
                    int a = __builtin_ctzll(m); m &= m - 1;
                    pr_row[n_pre] = i; pr_a[n_pre] = a; n_pre++;
                }
            }
            for (int p = 0; p < n_pre; ++p) {
                int tmp = zs_mask & ~(1 << pr_row[p]);
                while (tmp) {
                    int k = __builtin_ctz(tmp); tmp &= tmp - 1;
                    bh[p][k] = get_hit_mask(pr_row[p], pr_a[p], k, U[k]) & j_base_mask;
                }
            }
        }

        int chosen_q[L];
        int nq = 0;
        uint32_t bm = best_mask;
        while (bm) {
            int j = __builtin_ctz(bm); bm &= bm - 1;
            int q = chk_q[best_row][best_a][j];
            forb.set_forb(q);
            chosen_q[nq++] = q;

            bool killed = false;
            if (n_pre > 0) {
                int child_z = zmask;
                int s1 = s1mask;
                while (s1) {
                    int k = __builtin_ctz(s1); s1 &= s1 - 1;
                    if (!(U[k] & q_bit[q][k])) child_z |= (1 << k);
                }
                if (__builtin_popcount(child_z) >= 2) {
                    for (int p = 0; p < n_pre; ++p) {
                        int orow = pr_row[p], oa = pr_a[p];
                        if (orow != best_row && q_chk[q][orow] == oa) continue;
                        uint32_t m = j_base_mask;
                        int tmp = child_z & ~(1 << orow);
                        while (tmp) {
                            int k = __builtin_ctz(tmp); tmp &= tmp - 1;
                            int d = q_chk[q][k] - oa;
                            if (d < 0) d += P;
                            m &= (bh[p][k] ^ sb_tbl[orow][k][d]);
                            if (!m) { killed = true; break; }
                        }
                        if (killed) break;
                    }
                }
            }
            if (killed) { pk++; continue; }

            path.push_back(q);
            uint64_t U2[J];
            for (int k = 0; k < J; ++k) U2[k] = U[k] ^ q_bit[q][k];
            dfs(r - 1, U2);
            path.pop_back();
        }
        for (int t = 0; t < nq; ++t) forb.clr_forb(chosen_q[t]);
    }
};

struct Task4 {
    int grp_id; // (j0, j1) index in 0..179
    int j0, j1;
    uint16_t q[4];
    uint16_t extra_forb[80];
    uint8_t n_extra;
};

vector<Task4> build_tasks4() {
    vector<Task4> tasks;
    int grp = 0;
    for (int j0 = 0; j0 <= 14; ++j0) {
        int q0 = j0 * P;
        int a0 = q_chk[q0][0], a1 = q_chk[q0][1];
        for (int j1 = j0 + 1; j1 < L; ++j1) {
            int q1 = chk_q[0][a0][j1];
            for (int j2 = j0 + 1; j2 < L; ++j2) {
                int q2 = chk_q[1][a1][j2];
                uint64_t U3[J];
                for (int k = 0; k < J; ++k) U3[k] = q_bit[q0][k] ^ q_bit[q1][k] ^ q_bit[q2][k];
                Forb f;
                for (int j = 0; j < j0; ++j) for (int b = 0; b < P; ++b) f.set_forb(j*P+b);
                f.set_forb(q0);
                vector<uint16_t> ef;
                for (int jj = j0 + 1; jj <= j1; ++jj) { int qq = chk_q[0][a0][jj]; f.set_forb(qq); ef.push_back((uint16_t)qq); }
                for (int jj = j0 + 1; jj <= j2; ++jj) { int qq = chk_q[1][a1][jj]; f.set_forb(qq); ef.push_back((uint16_t)qq); }
                int brow = -1, min_u = 999;
                for (int i = 0; i < J; ++i) {
                    int ui = __builtin_popcountll(U3[i]);
                    if (ui > 0 && ui < min_u) { min_u = ui; brow = i; }
                }
                int ab = __builtin_ctzll(U3[brow]);
                vector<uint16_t> ef2 = ef;
                for (int j3 = j0; j3 < L; ++j3) {
                    int q3 = chk_q[brow][ab][j3];
                    if (f.is_forb(q3)) continue;
                    f.set_forb(q3);
                    ef2.push_back((uint16_t)q3);
                    assert(ef2.size() <= 80);
                    Task4 tk;
                    tk.grp_id = grp; tk.j0 = j0; tk.j1 = j1;
                    tk.q[0] = (uint16_t)q0; tk.q[1] = (uint16_t)q1;
                    tk.q[2] = (uint16_t)q2; tk.q[3] = (uint16_t)q3;
                    tk.n_extra = (uint8_t)ef2.size();
                    memcpy(tk.extra_forb, ef2.data(), ef2.size() * sizeof(uint16_t));
                    tasks.push_back(tk);
                }
            }
            grp++;
        }
    }
    return tasks;
}

struct GrpRec {
    int j0 = 0, j1 = 0;
    uint64_t tasks = 0, nodes = 0, pk = 0, sub_nodes = 0, hits = 0;
};

void run_sector(const string& sector_name, const int mat[J][L], int W, const string& transcript_path) {
    init_tables(mat);
    auto tasks = build_tasks4();
    int n_grp = 180;
    vector<GrpRec> recs(n_grp);
    {
        int g = 0;
        for (int j0 = 0; j0 <= 14; ++j0)
            for (int j1 = j0 + 1; j1 < L; ++j1) { recs[g].j0 = j0; recs[g].j1 = j1; g++; }
    }

    double t0 = omp_get_wtime();
    atomic<size_t> done_tasks(0);
    mutex hit_mtx;
    vector<vector<int>> all_witnesses;

    #pragma omp parallel
    {
        vector<GrpRec> loc(n_grp);
        #pragma omp for schedule(dynamic, 1)
        for (size_t t = 0; t < tasks.size(); ++t) {
            const auto& tk = tasks[t];
            Solver sol;
            sol.min_j = tk.j0;
            sol.j_base_mask = MASK20 & (~0U << tk.j0);
            for (int j = 0; j < tk.j0; ++j) for (int b = 0; b < P; ++b) sol.forb.set_forb(j*P+b);
            sol.forb.set_forb(tk.q[0]);
            for (int e = 0; e < tk.n_extra; ++e) sol.forb.set_forb(tk.extra_forb[e]);
            uint64_t U[J]{};
            for (int idx = 0; idx < 4; ++idx) {
                sol.path.push_back(tk.q[idx]);
                for (int k = 0; k < J; ++k) U[k] ^= q_bit[tk.q[idx]][k];
            }
            sol.dfs(W - 4, U);
            auto& r = loc[tk.grp_id];
            r.tasks++;
            r.nodes += sol.nodes;
            r.pk += sol.pk;
            r.sub_nodes += sol.sub_nodes;
            r.hits += sol.hits;

            if (!sol.witnesses.empty()) {
                lock_guard<mutex> lk(hit_mtx);
                for (auto& w : sol.witnesses) {
                    sort(w.begin(), w.end());
                    all_witnesses.push_back(w);
                    cout << "  [HIT!] sector=" << sector_name << " W<=" << W << " weight=" << w.size() << " support:";
                    for (int q : w) cout << " (" << (q/P) << "," << (q%P) << ")";
                    cout << endl << flush;
                }
            }
            size_t d = done_tasks.fetch_add(1, memory_order_relaxed) + 1;
            if (W >= 18 && (d % 2000 == 0 || d == tasks.size())) {
                double el = omp_get_wtime() - t0;
                #pragma omp critical(prog)
                cout << "  [" << sector_name << " W=" << W << "] progress " << d << "/" << tasks.size()
                     << " (" << fixed << setprecision(1) << (100.0 * d / tasks.size()) << "%) elapsed="
                     << el << "s" << endl << flush;
            }
        }
        #pragma omp critical(merge)
        for (int g = 0; g < n_grp; ++g) {
            recs[g].tasks += loc[g].tasks;
            recs[g].nodes += loc[g].nodes;
            recs[g].pk += loc[g].pk;
            recs[g].sub_nodes += loc[g].sub_nodes;
            recs[g].hits += loc[g].hits;
        }
    }

    double dt = omp_get_wtime() - t0;
    uint64_t tot_tasks = 0, tot_nodes = 0, tot_pk = 0, tot_sub = 0, tot_hits = 0;
    for (const auto& r : recs) {
        tot_tasks += r.tasks; tot_nodes += r.nodes; tot_pk += r.pk;
        tot_sub += r.sub_nodes; tot_hits += r.hits;
    }
    cout << "DONE " << sector_name << " W=" << W << ": time=" << fixed << setprecision(3) << dt << "s"
         << " tasks=" << tot_tasks << " nodes=" << tot_nodes << " pk=" << tot_pk
         << " sub=" << tot_sub << " hits=" << tot_hits
         << " (" << setprecision(1) << ((tot_nodes + tot_pk) / max(dt, 1e-6) / 1e6) << " Meff/s)" << endl << flush;

    if (!transcript_path.empty()) {
        ofstream fout(transcript_path);
        fout << "# PC-090102 exact transcript sector=" << sector_name << " W=" << W
             << " total_tasks=" << tot_tasks << " total_nodes=" << tot_nodes
             << " total_pk=" << tot_pk << " total_sub=" << tot_sub
             << " total_hits=" << tot_hits << "\n";
        fout << "# grp j0 j1 tasks nodes pk sub_nodes hits\n";
        for (int g = 0; g < n_grp; ++g) {
            fout << g << " " << recs[g].j0 << " " << recs[g].j1 << " "
                 << recs[g].tasks << " " << recs[g].nodes << " "
                 << recs[g].pk << " " << recs[g].sub_nodes << " " << recs[g].hits << "\n";
        }
        if (!all_witnesses.empty()) {
            for (const auto& w : all_witnesses) {
                fout << "# WITNESS weight=" << w.size();
                for (int q : w) fout << " " << q;
                fout << "\n";
            }
        }
    }
}

int main(int argc, char** argv) {
    string cpm = "PP37J5L20.cpm";
    string mode = "bench";
    int W = 16;
    string out = "";
    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--cpm" && i + 1 < argc) cpm = argv[++i];
        else if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--W" && i + 1 < argc) W = atoi(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
    }
    read_cpm(cpm);
    if (mode == "Hx") {
        run_sector("Hx", E_mat, W, out);
    } else if (mode == "Hz") {
        run_sector("Hz", D_mat, W, out);
    } else if (mode == "both") {
        for (int w : {6, 8, 10, 12, 14, 16, 18}) {
            if (w > W) break;
            string ohx = out.empty() ? "" : (out + "_Hx_W" + to_string(w) + ".txt");
            string ohz = out.empty() ? "" : (out + "_Hz_W" + to_string(w) + ".txt");
            run_sector("Hx", E_mat, w, ohx);
            run_sector("Hz", D_mat, w, ohz);
        }
    } else {
        // Quick benchmark
        run_sector("Hx", E_mat, W, out);
    }
    return 0;
}
