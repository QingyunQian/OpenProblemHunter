// Exact Zero-Symmetry Distance Certifier for Weight-6, Degree-6 Binary CSS Quantum LDPC Codes
//
// Algorithm (100% exact, zero symmetry assumptions, deterministic):
//   For each Pauli side (X-logicals: ker(H_Z) \ row(H_X); Z-logicals: ker(H_X) \ row(H_Z)):
//   1. Any minimum-weight nontrivial logical v has a unique minimum-index coordinate q0 = min supp(v),
//      and at least one connected component of supp(v) in the check Tanner graph H_chk is itself
//      a nontrivial logical (otherwise v, being the XOR of stabilizers, would be a stabilizer).
//      Hence partitioning by root q0 in {0, ..., n-1} with x_q = 0 for all q < q0 and branching
//      only on unassigned qubits incident to currently unsatisfied checks is 100% lossless.
//   2. Two-way forced unit propagation:
//      - Unsatisfied check with 0 unassigned qubits => infeasible.
//      - Unsatisfied check with 1 unassigned qubit  => forced to 1.
//      - Satisfied check   with 1 unassigned qubit  => forced to 0.
//   3. Admissible lower bounds on additional weight-1 qubits needed:
//      - Degree-cover bound: greedy upper bound on checks covered per qubit from remaining degrees.
//      - Disjoint-packing bound: greedy vertex-disjoint subset of unsatisfied checks (each needs >=1 qubit).
//   4. Optional stabilizer half-weight pruning (enabled by default; disable with --no-stab-prune):
//      If |supp(v) \cap s| > |s|/2 for a stabilizer row s, then v XOR s lies in the same logical coset
//      with strictly smaller weight, contradicting minimality.
//   5. Every candidate with zero unsatisfied checks is tested for nontriviality via exact F_2 RREF
//      of the stabilizer matrix H_stab, and every returned witness is explicitly re-verified.
//
// Compile: g++ -O3 -fopenmp -std=c++20 certify_distance.cpp -o certify_distance
// Usage:   ./certify_distance <code.json> [--w-ub W] [--threads T] [--no-stab-prune]

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr int MAXW = 10; // supports up to 640 qubits

struct BitVec {
    uint64_t w[MAXW]{};
    inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
    inline void flip(int i) { w[i >> 6] ^= (1ULL << (i & 63)); }
    inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    inline void xor_with(const BitVec& o) {
        for (int i = 0; i < MAXW; ++i) w[i] ^= o.w[i];
    }
    inline bool is_zero() const {
        uint64_t acc = 0;
        for (int i = 0; i < MAXW; ++i) acc |= w[i];
        return acc == 0;
    }
};

struct RREF {
    std::vector<BitVec> rows;
    std::vector<int> pivs;

    void build(const std::vector<std::vector<int>>& mat, int n) {
        std::vector<BitVec> A;
        A.reserve(mat.size());
        for (const auto& r : mat) {
            BitVec bv;
            for (int q : r) bv.flip(q);
            A.push_back(bv);
        }
        int m = (int)A.size();
        int cur = 0;
        pivs.clear();
        for (int c = 0; c < n && cur < m; ++c) {
            int piv = -1;
            for (int i = cur; i < m; ++i) {
                if (A[i].test(c)) { piv = i; break; }
            }
            if (piv < 0) continue;
            if (piv != cur) std::swap(A[cur], A[piv]);
            for (int i = 0; i < m; ++i) {
                if (i != cur && A[i].test(c)) A[i].xor_with(A[cur]);
            }
            pivs.push_back(c);
            ++cur;
        }
        rows.assign(A.begin(), A.begin() + cur);
    }

    inline bool in_rowspace(BitVec v) const {
        for (size_t i = 0; i < pivs.size(); ++i) {
            if (v.test(pivs[i])) v.xor_with(rows[i]);
        }
        return v.is_zero();
    }
};

struct CSSSide {
    int n = 0, m_chk = 0, m_stab = 0;
    std::vector<std::vector<int>> chk_rows, stab_rows, q_to_chk, q_to_stab;
    std::vector<int> stab_half;
    RREF stab_rref;

    void init(int n_, const std::vector<std::vector<int>>& H_chk,
              const std::vector<std::vector<int>>& H_stab) {
        n = n_;
        chk_rows = H_chk;
        stab_rows = H_stab;
        m_chk = (int)chk_rows.size();
        m_stab = (int)stab_rows.size();
        q_to_chk.assign(n, {});
        q_to_stab.assign(n, {});
        for (int c = 0; c < m_chk; ++c) {
            for (int q : chk_rows[c]) q_to_chk[q].push_back(c);
        }
        stab_half.resize(m_stab);
        for (int s = 0; s < m_stab; ++s) {
            stab_half[s] = (int)stab_rows[s].size() / 2;
            for (int q : stab_rows[s]) q_to_stab[q].push_back(s);
        }
        stab_rref.build(stab_rows, n);
    }

    bool verify_witness(const std::vector<int>& wit) const {
        if (wit.empty()) return false;
        BitVec bv;
        for (int q : wit) {
            if (q < 0 || q >= n || bv.test(q)) return false;
            bv.set(q);
        }
        for (int c = 0; c < m_chk; ++c) {
            int p = 0;
            for (int q : chk_rows[c]) p ^= (int)bv.test(q);
            if (p != 0) return false;
        }
        return !stab_rref.in_rowspace(bv);
    }
};

struct Solver {
    const CSSSide& side;
    int n, m_chk, m_stab;
    std::vector<uint8_t> state; // 0=unassigned, 1=selected(1), 2=forbidden(0)
    std::vector<uint8_t> par;
    std::vector<int8_t> rem, stab_cnt;
    std::vector<int> unsat_list, unsat_pos, trail_q, cur_sel;
    BitVec cur_bv;
    int w_limit = 0;
    std::atomic<int>* global_best = nullptr;
    std::vector<int> witness;
    uint64_t nodes = 0;
    bool use_stab_pruning = true;

    Solver(const CSSSide& s, int wlim, std::atomic<int>* gb, bool stab_prune)
        : side(s), n(s.n), m_chk(s.m_chk), m_stab(s.m_stab),
          state(n, 0), par(m_chk, 0), rem(m_chk, 0), stab_cnt(m_stab, 0),
          unsat_pos(m_chk, -1), w_limit(wlim), global_best(gb),
          use_stab_pruning(stab_prune) {
        for (int c = 0; c < m_chk; ++c) rem[c] = (int8_t)side.chk_rows[c].size();
        trail_q.reserve(n);
        cur_sel.reserve(64);
        unsat_list.reserve(m_chk);
    }

    inline void add_unsat(int c) {
        unsat_pos[c] = (int)unsat_list.size();
        unsat_list.push_back(c);
    }
    inline void del_unsat(int c) {
        int pos = unsat_pos[c];
        int last = unsat_list.back();
        unsat_list[pos] = last;
        unsat_pos[last] = pos;
        unsat_list.pop_back();
        unsat_pos[c] = -1;
    }

    bool assign_and_propagate(int q0, uint8_t val0) {
        int q_head = (int)trail_q.size();
        auto enqueue = [&](int q, uint8_t val) -> bool {
            if (state[q] != 0) return state[q] == val;
            state[q] = val;
            trail_q.push_back(q);
            bool ok = true;
            if (val == 1) {
                cur_sel.push_back(q);
                cur_bv.set(q);
                if ((int)cur_sel.size() > w_limit) ok = false;
                for (int c : side.q_to_chk[q]) {
                    --rem[c];
                    par[c] ^= 1;
                    if (par[c]) add_unsat(c);
                    else del_unsat(c);
                }
                if (use_stab_pruning) {
                    for (int s : side.q_to_stab[q]) {
                        ++stab_cnt[s];
                        if (stab_cnt[s] > side.stab_half[s]) ok = false;
                    }
                }
            } else {
                for (int c : side.q_to_chk[q]) --rem[c];
            }
            return ok;
        };

        if (!enqueue(q0, val0)) return false;
        while (q_head < (int)trail_q.size()) {
            int q = trail_q[q_head++];
            uint8_t v = state[q];
            for (int c : side.q_to_chk[q]) {
                int r = rem[c];
                if (r == 0) {
                    if (par[c]) return false;
                } else if (r == 1) {
                    int uq = -1;
                    for (int x : side.chk_rows[c]) {
                        if (state[x] == 0) { uq = x; break; }
                    }
                    if (uq >= 0 && !enqueue(uq, par[c] ? 1 : 2)) return false;
                }
            }
            if (use_stab_pruning && v == 1) {
                for (int s : side.q_to_stab[q]) {
                    if (stab_cnt[s] == side.stab_half[s]) {
                        for (int x : side.stab_rows[s]) {
                            if (state[x] == 0 && !enqueue(x, 2)) return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    inline void undo_to(int mark) {
        while ((int)trail_q.size() > mark) {
            int q = trail_q.back();
            trail_q.pop_back();
            uint8_t v = state[q];
            state[q] = 0;
            if (v == 1) {
                cur_sel.pop_back();
                cur_bv.flip(q);
                for (int c : side.q_to_chk[q]) {
                    ++rem[c];
                    par[c] ^= 1;
                    if (par[c]) add_unsat(c);
                    else del_unsat(c);
                }
                if (use_stab_pruning) {
                    for (int s : side.q_to_stab[q]) --stab_cnt[s];
                }
            } else {
                for (int c : side.q_to_chk[q]) ++rem[c];
            }
        }
    }

    int compute_lb() const {
        int u = (int)unsat_list.size();
        if (u == 0) return 0;
        static thread_local int deg[640], touched[640];
        int nt = 0;
        for (int c : unsat_list) {
            for (int q : side.chk_rows[c]) {
                if (state[q] == 0) {
                    if (deg[q] == 0) touched[nt++] = q;
                    ++deg[q];
                }
            }
        }
        int cnt[7] = {0, 0, 0, 0, 0, 0, 0};
        int maxd = 0;
        for (int i = 0; i < nt; ++i) {
            int d = deg[touched[i]];
            if (d > 6) d = 6;
            ++cnt[d];
            if (d > maxd) maxd = d;
        }
        int lb_deg = 0, rem_u = u;
        for (int d = maxd; d >= 1 && rem_u > 0; --d) {
            int take = cnt[d];
            if (take * d >= rem_u) {
                lb_deg += (rem_u + d - 1) / d;
                rem_u = 0;
            } else {
                lb_deg += take;
                rem_u -= take * d;
            }
        }
        for (int i = 0; i < nt; ++i) deg[touched[i]] = 0;
        if (rem_u > 0) return 1000000;

        int lb_pack = 0;
        static thread_local uint8_t used_q[640];
        static thread_local int used_list[640];
        int nu = 0;
        for (int pass = 0; pass < 2; ++pass) {
            for (int c : unsat_list) {
                if ((pass == 0) ? (rem[c] > 3) : (rem[c] <= 3)) continue;
                bool ok = true;
                for (int q : side.chk_rows[c]) {
                    if (state[q] == 0 && used_q[q]) { ok = false; break; }
                }
                if (ok) {
                    ++lb_pack;
                    for (int q : side.chk_rows[c]) {
                        if (state[q] == 0) { used_q[q] = 1; used_list[nu++] = q; }
                    }
                }
            }
        }
        for (int i = 0; i < nu; ++i) used_q[used_list[i]] = 0;
        return std::max(lb_deg, lb_pack);
    }

    void dfs() {
        ++nodes;
        if (global_best) {
            int gb = global_best->load(std::memory_order_relaxed);
            if (gb - 1 < w_limit) w_limit = gb - 1;
        }
        int w = (int)cur_sel.size();
        if (w > w_limit) return;

        if (unsat_list.empty()) {
            if (!side.stab_rref.in_rowspace(cur_bv)) {
                witness = cur_sel;
                w_limit = w - 1;
                if (global_best) {
                    int prev = global_best->load(std::memory_order_relaxed);
                    while (w < prev && !global_best->compare_exchange_weak(prev, w, std::memory_order_relaxed)) {}
                }
            }
            return;
        }

        int lb = compute_lb();
        if (w + lb > w_limit) return;

        int best_c = -1, best_rem = 100;
        for (int c : unsat_list) {
            if (rem[c] < best_rem) {
                best_rem = rem[c];
                best_c = c;
                if (best_rem <= 2) break;
            }
        }

        int cands[8], scores[8], nc = 0;
        for (int q : side.chk_rows[best_c]) {
            if (state[q] == 0) cands[nc++] = q;
        }
        for (int i = 0; i < nc; ++i) {
            int sc = 0;
            for (int c : side.q_to_chk[cands[i]]) sc += par[c];
            scores[i] = sc;
        }
        for (int i = 0; i < nc; ++i) {
            for (int j = i + 1; j < nc; ++j) {
                if (scores[j] > scores[i]) {
                    std::swap(scores[i], scores[j]);
                    std::swap(cands[i], cands[j]);
                }
            }
        }

        int mark_outer = (int)trail_q.size();
        for (int i = 0; i < nc; ++i) {
            int q = cands[i];
            if (state[q] != 0) {
                if (state[q] == 1) { dfs(); break; }
                continue;
            }
            int mark_branch = (int)trail_q.size();
            if (assign_and_propagate(q, 1)) dfs();
            undo_to(mark_branch);
            if ((int)cur_sel.size() > w_limit) break;
            if (!assign_and_propagate(q, 2)) break;
        }
        undo_to(mark_outer);
    }

    void solve_root(int q0) {
        int mark = (int)trail_q.size();
        bool ok = true;
        for (int q = 0; q < q0; ++q) {
            if (!assign_and_propagate(q, 2)) { ok = false; break; }
        }
        if (ok && assign_and_propagate(q0, 1)) dfs();
        undo_to(mark);
    }
};

// Minimal JSON parser for {"n": ..., "HX": [[...]], "HZ": [[...]]}
static std::vector<std::vector<int>> parse_2d_array(const std::string& s, size_t start_pos) {
    std::vector<std::vector<int>> res;
    size_t i = s.find('[', start_pos);
    if (i == std::string::npos) return res;
    ++i;
    while (i < s.size()) {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t' || s[i] == ',')) ++i;
        if (i >= s.size() || s[i] == ']') break;
        if (s[i] == '[') {
            ++i;
            std::vector<int> row;
            while (i < s.size()) {
                while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t' || s[i] == ',')) ++i;
                if (i >= s.size() || s[i] == ']') { ++i; break; }
                int val = 0;
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') {
                    val = val * 10 + (s[i] - '0');
                    ++i;
                }
                row.push_back(val);
            }
            res.push_back(std::move(row));
        } else {
            ++i;
        }
    }
    return res;
}

static int parse_int_field(const std::string& s, const std::string& key) {
    std::string pat = "\"" + key + "\"";
    size_t pos = s.find(pat);
    if (pos == std::string::npos) return -1;
    pos = s.find(':', pos + pat.size());
    if (pos == std::string::npos) return -1;
    ++pos;
    while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
    int val = 0;
    while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
        val = val * 10 + (s[pos] - '0');
        ++pos;
    }
    return val;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: certify_distance <code.json> [--w-ub W] [--threads T] [--no-stab-prune]\n";
        return 1;
    }
    std::string path = argv[1];
    int w_ub = 24;
    int threads = 16;
    bool stab_prune = true;
    for (int i = 2; i < argc; ++i) {
        if (std::strcmp(argv[i], "--w-ub") == 0 && i + 1 < argc) w_ub = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--no-stab-prune") == 0) stab_prune = false;
    }

    std::ifstream f(path);
    if (!f) { std::cerr << "Error: cannot open " << path << "\n"; return 1; }
    std::ostringstream ss;
    ss << f.rdbuf();
    std::string txt = ss.str();

    int n = parse_int_field(txt, "n");
    if (n <= 0 || n > MAXW * 64) { std::cerr << "Error: invalid n=" << n << "\n"; return 1; }
    std::vector<std::vector<int>> HX, HZ;
    auto px = txt.find("\"HX\"");
    auto pz = txt.find("\"HZ\"");
    if (px == std::string::npos || pz == std::string::npos) {
        std::cerr << "Error: missing HX/HZ fields\n";
        return 1;
    }
    HX = parse_2d_array(txt, px);
    HZ = parse_2d_array(txt, pz);

    // Structural CSS check
    int max_wX = 0, max_wZ = 0;
    std::vector<int> deg(n, 0);
    for (const auto& r : HX) {
        max_wX = std::max(max_wX, (int)r.size());
        for (int q : r) ++deg[q];
    }
    for (const auto& r : HZ) {
        max_wZ = std::max(max_wZ, (int)r.size());
        for (int q : r) ++deg[q];
    }
    int max_deg = *std::max_element(deg.begin(), deg.end());
    for (size_t i = 0; i < HX.size(); ++i) {
        BitVec bx;
        for (int q : HX[i]) bx.flip(q);
        for (size_t j = 0; j < HZ.size(); ++j) {
            int ov = 0;
            for (int q : HZ[j]) ov ^= (int)bx.test(q);
            if (ov != 0) {
                std::cerr << "Error: H_X H_Z^T != 0 at (" << i << "," << j << ")\n";
                return 2;
            }
        }
    }

#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif

    CSSSide sideX, sideZ;
    sideX.init(n, HZ, HX);
    sideZ.init(n, HX, HZ);
    int rx = (int)sideX.stab_rref.pivs.size();
    int rz = (int)sideZ.stab_rref.pivs.size();
    int k = n - rx - rz;

    std::cout << "CODE n=" << n << " mX=" << HX.size() << " mZ=" << HZ.size()
              << " rankX=" << rx << " rankZ=" << rz << " k=" << k
              << " max_wX=" << max_wX << " max_wZ=" << max_wZ << " max_deg=" << max_deg
              << " w_ub=" << w_ub << " stab_prune=" << (stab_prune ? 1 : 0) << "\n";

    auto run_side = [&](const CSSSide& side, const char* label) -> int {
        auto t0 = std::chrono::steady_clock::now();
        std::atomic<int> gbest(w_ub + 1);
        std::vector<std::vector<int>> wits(n);
        std::atomic<uint64_t> total_nodes(0);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int q0 = 0; q0 < n; ++q0) {
            int cur_ub = gbest.load(std::memory_order_relaxed) - 1;
            if (cur_ub < 1) continue;
            Solver slv(side, cur_ub, &gbest, stab_prune);
            slv.solve_root(q0);
            total_nodes.fetch_add(slv.nodes, std::memory_order_relaxed);
            if (!slv.witness.empty()) wits[q0] = std::move(slv.witness);
        }
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        int best = gbest.load();
        std::vector<int> best_wit;
        for (int q0 = 0; q0 < n; ++q0) {
            if (!wits[q0].empty() && (int)wits[q0].size() == best) {
                best_wit = wits[q0];
                break;
            }
        }
        if (best <= w_ub) {
            if (!side.verify_witness(best_wit)) {
                std::cerr << "INTERNAL ERROR: witness verification failed!\n";
                std::exit(3);
            }
            std::sort(best_wit.begin(), best_wit.end());
            std::cout << "  " << label << ": EXACT d = " << best
                      << " (nodes=" << total_nodes.load() << ", time=" << dt << "s) witness=[";
            for (size_t i = 0; i < best_wit.size(); ++i) std::cout << (i ? "," : "") << best_wit[i];
            std::cout << "]\n";
            return best;
        } else {
            std::cout << "  " << label << ": CERTIFIED d >= " << (w_ub + 1)
                      << " (nodes=" << total_nodes.load() << ", time=" << dt << "s)\n";
            return w_ub + 1;
        }
    };

    int dX = run_side(sideX, "d_X");
    int dZ = run_side(sideZ, "d_Z");
    int d = std::min(dX, dZ);
    std::cout << "SUMMARY [[" << n << "," << k << "," << d << "]] d_X=" << dX << " d_Z=" << dZ
              << " eff=" << ((double)k * d * d / (double)n) << "\n";
    return 0;
}
