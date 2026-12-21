// Historical experiment, superseded by cpp/graph.cpp and graph_verify.py.
// The floating-point pass below is not a certificate. The old error estimate was incomplete.
// Self-contained C++17 + OpenMP exhaustive verifier for PC-90420:
//   1. Exact integer extraction of all distinct H-projected signed weight-enumerator
//      B-tuples for n = 5 (all 2,423,520 pure stabilizer states -> 441 orbits) and
//      n = 6 (all 315,057,600 pure stabilizer states -> 2,766 orbits), with exact
//      divisibility checks (rem_err == 0) and optional comparison against
//      data/certificates_data.json.
//   2. Historical floating-point screen of
//      |P_sigma(z*)| <= (d*)^7 across all 81,284,860,800 pure 7-qubit stabilizer
//      states, recording the spectral gap below (d*)^7 and recovering exact integer
//      B-tuples for every state within 0.01 of (d*)^7.
//
// Compile:
//   g++ -O3 -std=c++17 -fopenmp cpp/verify_exhaustive_n6_n7.cpp -o verify_exhaustive_n6_n7
// Run:
//   ./verify_exhaustive_n6_n7 --n56 [--json data/certificates_data.json]
//   ./verify_exhaustive_n6_n7 --n7
//   ./verify_exhaustive_n6_n7 --all [--json data/certificates_data.json]

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

using namespace std;

static inline void fwht_ll(vector<long long>& a) {
    int n = (int)a.size();
    for (int len = 1; len < n; len <<= 1) {
        for (int i = 0; i < n; i += (len << 1)) {
            for (int j = 0; j < len; j++) {
                long long u = a[i + j], v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
        }
    }
}

static inline void fwht_ri(double* __restrict__ re, double* __restrict__ im, int n) {
    for (int len = 1; len < n; len <<= 1) {
        for (int i = 0; i < n; i += (len << 1)) {
            for (int j = 0; j < len; j++) {
                double ur = re[i + j], vr = re[i + j + len];
                double ui = im[i + j], vi = im[i + j + len];
                re[i + j] = ur + vr;
                re[i + j + len] = ur - vr;
                im[i + j] = ui + vi;
                im[i + j + len] = ui - vi;
            }
        }
    }
}

struct Subspace {
    int k;
    vector<int> pivots;
    vector<int> basis;
};

static void gen_rref_subspaces(int n, int k, vector<Subspace>& out) {
    if (k == 0) {
        out.push_back({0, {}, {}});
        return;
    }
    vector<int> comb(k);
    function<void(int, int)> dfs = [&](int idx, int start) {
        if (idx == k) {
            vector<int> non_piv;
            for (int j = 0; j < n; j++) {
                bool is_p = false;
                for (int p : comb) if (p == j) is_p = true;
                if (!is_p) non_piv.push_back(j);
            }
            vector<pair<int, int>> free_pos;
            for (int i = 0; i < k; i++)
                for (int j : non_piv)
                    if (j > comb[i]) free_pos.push_back({i, j});
            int nf = (int)free_pos.size();
            for (int bits = 0; bits < (1 << nf); bits++) {
                vector<int> basis(k, 0);
                for (int i = 0; i < k; i++) basis[i] = 1 << (n - 1 - comb[i]);
                for (int b = 0; b < nf; b++)
                    if ((bits >> b) & 1) basis[free_pos[b].first] |= (1 << (n - 1 - free_pos[b].second));
                out.push_back({k, comb, basis});
            }
            return;
        }
        for (int v = start; v <= n - (k - idx); v++) {
            comb[idx] = v;
            dfs(idx + 1, v + 1);
        }
    };
    dfs(0, 0);
}

static long long expected_stab_count(int n) {
    long long res = 1LL << n;
    for (int k = 1; k <= n; k++) res *= ((1LL << k) + 1LL);
    return res;
}

// Exact integer extraction of all distinct B-tuples for n in {5, 6}.
static set<vector<int>> extract_exact_orbits_n56(int n) {
    assert(n == 5 || n == 6);
    int dim = 1 << n;
    const int us[6] = {1, -1, 2, -2, 3, -3};
    vector<vector<vector<long long>>> Ms(6, vector<vector<long long>>(dim, vector<long long>(dim, 1)));
    for (int iu = 0; iu < 6; iu++) {
        int u = us[iu];
        int m1[2][2] = {{1 + u, u}, {u, 1 - u}};
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                long long val = 1;
                for (int b = 0; b < n; b++) val *= m1[(i >> b) & 1][(j >> b) & 1];
                Ms[iu][i][j] = val;
            }
        }
    }

    struct Task { int k; vector<int> supp; int c; };
    vector<Task> tasks;
    for (int k = 0; k <= n; k++) {
        vector<Subspace> subs;
        gen_rref_subspaces(n, k, subs);
        int m_u = 1 << k;
        for (auto& sub : subs) {
            vector<int> K_elems(m_u, 0);
            for (int u = 0; u < m_u; u++) {
                int x = 0;
                for (int j = 0; j < k; j++) if ((u >> j) & 1) x ^= sub.basis[j];
                K_elems[u] = x;
            }
            vector<int> non_piv;
            for (int j = 0; j < n; j++) {
                bool is_p = false;
                for (int p : sub.pivots) if (p == j) is_p = true;
                if (!is_p) non_piv.push_back(j);
            }
            for (int x0_idx = 0; x0_idx < (1 << (n - k)); x0_idx++) {
                int x0 = 0;
                for (int idx = 0; idx < n - k; idx++)
                    if ((x0_idx >> idx) & 1) x0 |= (1 << (n - 1 - non_piv[idx]));
                vector<int> supp(m_u);
                for (int u = 0; u < m_u; u++) supp[u] = x0 ^ K_elems[u];
                for (int c = 0; c < m_u; c++) tasks.push_back({k, supp, c});
            }
        }
    }

    double t0 = omp_get_wtime();
    set<vector<int>> global_Bs;
    long long total_states = 0;
    long long rem_err = 0;

    #pragma omp parallel
    {
        set<vector<int>> local_Bs;
        long long ltot = 0, lrem = 0;
        #pragma omp for schedule(dynamic, 1)
        for (size_t tid = 0; tid < tasks.size(); tid++) {
            int k = tasks[tid].k;
            const auto& supp = tasks[tid].supp;
            int c = tasks[tid].c;
            int m_u = 1 << k;
            int num_Q = 1 << (k * (k - 1) / 2);
            long long mask_k = (1LL << k) - 1;

            long long M_sub[6][64][64];
            for (int iu = 0; iu < 6; iu++)
                for (int u = 0; u < m_u; u++)
                    for (int w = 0; w < m_u; w++)
                        M_sub[iu][u][w] = Ms[iu][supp[u]][supp[w]];

            int base_sgn[64];
            for (int u = 0; u < m_u; u++)
                base_sgn[u] = ((__builtin_popcount(c & u) >> 1) & 1) ? -1 : 1;

            int pair_u[64];
            for (int u = 0; u < m_u; u++) {
                int mask = 0, pidx = 0;
                for (int a = 0; a < k; a++)
                    for (int b = a + 1; b < k; b++) {
                        if (((u >> a) & 1) && ((u >> b) & 1)) mask |= (1 << pidx);
                        pidx++;
                    }
                pair_u[u] = mask;
            }

            int valid_t[64], n_vt = 0;
            for (int t = 0; t < m_u; t++)
                if ((__builtin_popcount(c & t) & 1) == 0) valid_t[n_vt++] = t;

            vector<long long> f[6];
            for (int iu = 0; iu < 6; iu++) f[iu].resize(m_u);
            int sgn[64];
            for (int Q = 0; Q < num_Q; Q++) {
                for (int u = 0; u < m_u; u++)
                    sgn[u] = (__builtin_popcount(Q & pair_u[u]) & 1) ? -base_sgn[u] : base_sgn[u];
                for (int iu = 0; iu < 6; iu++) fill(f[iu].begin(), f[iu].end(), 0);
                for (int ti = 0; ti < n_vt; ti++) {
                    int t = valid_t[ti];
                    long long s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0;
                    for (int u = 0; u < m_u; u++) {
                        int p = sgn[u] * sgn[u ^ t];
                        s0 += p * M_sub[0][u][u ^ t];
                        s1 += p * M_sub[1][u][u ^ t];
                        s2 += p * M_sub[2][u][u ^ t];
                        s3 += p * M_sub[3][u][u ^ t];
                        s4 += p * M_sub[4][u][u ^ t];
                        s5 += p * M_sub[5][u][u ^ t];
                    }
                    f[0][t] = s0; f[1][t] = s1; f[2][t] = s2;
                    f[3][t] = s3; f[4][t] = s4; f[5][t] = s5;
                }
                for (int iu = 0; iu < 6; iu++) fwht_ll(f[iu]);
                for (int d = 0; d < m_u; d++) {
                    for (int iu = 0; iu < 6; iu++)
                        if ((f[iu][d] & mask_k) != 0) lrem++;
                    long long v1p = f[0][d] >> k, v1m = f[1][d] >> k;
                    long long v2p = f[2][d] >> k, v2m = f[3][d] >> k;
                    long long v3p = f[4][d] >> k, v3m = f[5][d] >> k;

                    long long e1 = (v1p + v1m) / 2 - 1;
                    long long e2 = ((v2p + v2m) / 2 - 1) / 4;
                    long long e3 = ((v3p + v3m) / 2 - 1) / 9;
                    long long num6 = 3 * (e3 - e1) - 8 * (e2 - e1);
                    if (num6 % 120 != 0) lrem++;
                    long long B6 = num6 / 120;
                    long long num4 = (e2 - e1) - 15 * B6;
                    if (num4 % 3 != 0) lrem++;
                    long long B4 = num4 / 3;
                    long long B2 = e1 - B4 - B6;

                    long long o1 = (v1p - v1m) / 2;
                    long long o2 = (v2p - v2m) / 4;
                    long long o3 = (v3p - v3m) / 6;
                    long long num5 = 3 * (o3 - o1) - 8 * (o2 - o1);
                    if (num5 % 120 != 0) lrem++;
                    long long B5 = num5 / 120;
                    long long num3 = (o2 - o1) - 15 * B5;
                    if (num3 % 3 != 0) lrem++;
                    long long B3 = num3 / 3;
                    long long B1 = o1 - B3 - B5;

                    if (n == 5) {
                        if (B6 != 0) lrem++;
                        local_Bs.insert({1, (int)B1, (int)B2, (int)B3, (int)B4, (int)B5});
                    } else {
                        local_Bs.insert({1, (int)B1, (int)B2, (int)B3, (int)B4, (int)B5, (int)B6});
                    }
                }
                ltot += m_u;
            }
        }
        #pragma omp critical
        {
            total_states += ltot;
            rem_err += lrem;
            for (auto& v : local_Bs) global_Bs.insert(v);
        }
    }
    double dt = omp_get_wtime() - t0;
    long long exp_tot = expected_stab_count(n);
    cout << "[n=" << n << "] Checked " << total_states << " / " << exp_tot
         << " stabilizer states in " << fixed << setprecision(2) << dt << "s: "
         << global_Bs.size() << " distinct exact B-tuples, rem_err=" << rem_err << endl;
    assert(total_states == exp_tot);
    assert(rem_err == 0);
    return global_Bs;
}

// Parse an array of integer arrays for key `"n5_orbits"` or `"n6_orbits"` from JSON.
static set<vector<int>> parse_orbits_from_json(const string& path, const string& key) {
    ifstream fin(path);
    if (!fin) {
        cerr << "ERROR: cannot open " << path << endl;
        exit(1);
    }
    stringstream buf;
    buf << fin.rdbuf();
    string s = buf.str();
    size_t pos = s.find("\"" + key + "\"");
    assert(pos != string::npos);
    pos = s.find('[', pos);
    assert(pos != string::npos);
    pos++; // inside outer '['
    set<vector<int>> out;
    while (pos < s.size()) {
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == ',' || s[pos] == '\n' || s[pos] == '\r')) pos++;
        if (s[pos] == ']') break;
        assert(s[pos] == '[');
        pos++;
        vector<int> row;
        while (pos < s.size() && s[pos] != ']') {
            while (pos < s.size() && (s[pos] == ' ' || s[pos] == ',')) pos++;
            if (s[pos] == ']') break;
            size_t endp = pos;
            if (s[endp] == '-') endp++;
            while (endp < s.size() && isdigit((unsigned char)s[endp])) endp++;
            row.push_back(stoi(s.substr(pos, endp - pos)));
            pos = endp;
        }
        assert(s[pos] == ']');
        pos++;
        out.insert(row);
    }
    return out;
}

// Exact integer B-tuple recovery for n=7 near-extremizers
static long long M_int7[7][128][128];
static const int u_vals7[7] = {1, -1, 2, -2, 3, -3, 4};

static array<long long, 8> exact_B_tuple_n7(int k, const vector<int>& supp, const int* sgn_q, int c, int d) {
    int m_u = 1 << k;
    int sgn[128], par[128];
    for (int u = 0; u < m_u; u++) {
        int db = __builtin_popcount(d & u) & 1;
        sgn[u] = db ? -sgn_q[u] : sgn_q[u];
        par[u] = __builtin_popcount(c & u) & 1;
    }
    long long vals[7];
    for (int iu = 0; iu < 7; iu++) {
        long long tot = 0;
        for (int u = 0; u < m_u; u++) {
            for (int w = 0; w < m_u; w++) {
                if (par[u] == par[w]) tot += (sgn[u] * sgn[w]) * M_int7[iu][supp[u]][supp[w]];
            }
        }
        assert((tot & ((1LL << k) - 1)) == 0);
        vals[iu] = tot >> k;
    }
    long long e1 = (vals[0] + vals[1]) / 2 - 1;
    long long e2 = ((vals[2] + vals[3]) / 2 - 1) / 4;
    long long e3 = ((vals[4] + vals[5]) / 2 - 1) / 9;
    long long B6 = (3 * (e3 - e1) - 8 * (e2 - e1)) / 120;
    long long B4 = ((e2 - e1) - 15 * B6) / 3;
    long long B2 = e1 - B4 - B6;

    long long o1 = (vals[0] - vals[1]) / 2;
    long long o2 = (vals[2] - vals[3]) / 4;
    long long o3 = (vals[4] - vals[5]) / 6;
    long long f4_odd = vals[6] - (1 + 16 * B2 + 256 * B4 + 4096 * B6);
    assert(f4_odd % 4 == 0);
    long long o4 = f4_odd / 4;
    long long A = 3 * (o3 - o1) - 8 * (o2 - o1);
    long long B = 3 * (o4 - o1) - 15 * (o2 - o1);
    assert(A % 120 == 0 && B % 540 == 0);
    long long x1 = A / 120;
    long long x2 = B / 540;
    assert((x2 - x1) % 7 == 0);
    long long B7 = (x2 - x1) / 7;
    long long B5 = x1 - 14 * B7;
    assert((o2 - o1 - 15 * B5 - 63 * B7) % 3 == 0);
    long long B3 = (o2 - o1 - 15 * B5 - 63 * B7) / 3;
    long long B1 = o1 - B3 - B5 - B7;
    return {1, B1, B2, B3, B4, B5, B6, B7};
}

static void run_exhaustive_n7() {
    double s2 = sqrt(2.0);
    double a = 1.9;
    for (int it = 0; it < 60; it++) {
        double f = 3 * a * a * a - 2 * s2 * a * a - 4 * a - 2 * s2;
        double df = 9 * a * a - 4 * s2 * a - 4;
        a -= f / df;
    }
    complex<double> z_star(a, a);
    double d_star = abs(complex<double>(1.0, 0.0) + z_star / s2);
    int n = 7, dim = 1 << n;
    double d7 = pow(d_star, 7);
    double thresh = d7 - 0.01;
    double thresh2 = thresh * thresh;

    for (int iu = 0; iu < 7; iu++) {
        int u = u_vals7[iu];
        int m1[2][2] = {{1 + u, u}, {u, 1 - u}};
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++) {
                long long v = 1;
                for (int b = 0; b < n; b++) v *= m1[(i >> b) & 1][(j >> b) & 1];
                M_int7[iu][i][j] = v;
            }
    }

    complex<double> m1[2][2] = {
        {complex<double>(1.0, 0.0) + z_star / s2, z_star / s2},
        {z_star / s2, complex<double>(1.0, 0.0) - z_star / s2}
    };
    static double M_re[128][128], M_im[128][128];
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            complex<double> val = 1.0;
            for (int b = 0; b < n; b++) val *= m1[(i >> b) & 1][(j >> b) & 1];
            M_re[i][j] = val.real();
            M_im[i][j] = val.imag();
        }

    struct Task { int k; vector<int> supp; int c; long long mult; int qs; int qe; };
    vector<Task> tasks;
    for (int k = 0; k <= n; k++) {
        vector<Subspace> subs;
        gen_rref_subspaces(n, k, subs);
        int m_u = 1 << k;
        int num_Q = 1 << (k * (k - 1) / 2);
        for (auto& sub : subs) {
            vector<int> K_elems(m_u, 0);
            for (int u = 0; u < m_u; u++) {
                int x = 0;
                for (int j = 0; j < k; j++) if ((u >> j) & 1) x ^= sub.basis[j];
                K_elems[u] = x;
            }
            vector<int> non_piv;
            for (int j = 0; j < n; j++) {
                bool is_p = false;
                for (int p : sub.pivots) if (p == j) is_p = true;
                if (!is_p) non_piv.push_back(j);
            }
            for (int x0_idx = 0; x0_idx < (1 << (n - k)); x0_idx++) {
                int x0 = 0;
                for (int idx = 0; idx < n - k; idx++)
                    if ((x0_idx >> idx) & 1) x0 |= (1 << (n - 1 - non_piv[idx]));
                vector<int> supp(m_u);
                for (int u = 0; u < m_u; u++) supp[u] = x0 ^ K_elems[u];
                if (k == 7) {
                    // Exact S_7 permutation symmetry on c for the unique k=7 full subspace F_2^7
                    int binom[8] = {1, 7, 21, 35, 35, 21, 7, 1};
                    for (int w = 0; w <= 7; w++) {
                        int c = (1 << w) - 1;
                        int chunk = 16384;
                        for (int qs = 0; qs < num_Q; qs += chunk)
                            tasks.push_back({k, supp, c, binom[w], qs, min(num_Q, qs + chunk)});
                    }
                } else {
                    for (int c = 0; c < m_u; c++) tasks.push_back({k, supp, c, 1, 0, num_Q});
                }
            }
        }
    }

    double t0 = omp_get_wtime();
    double gmax = 0.0, second_max = 0.0;
    long long total_states = 0, near_count = 0;
    set<array<long long, 8>> near_Bs;

    #pragma omp parallel
    {
        double lmax = 0.0, lsec = 0.0;
        long long ltot = 0, lnear = 0;
        set<array<long long, 8>> lBs;
        #pragma omp for schedule(dynamic, 1)
        for (size_t tid = 0; tid < tasks.size(); tid++) {
            int k = tasks[tid].k;
            const auto& supp = tasks[tid].supp;
            int c = tasks[tid].c;
            long long mult = tasks[tid].mult;
            int qs = tasks[tid].qs, qe = tasks[tid].qe;
            int m_u = 1 << k;
            double inv_mu2 = 1.0 / ((double)m_u * (double)m_u);

            double sub_re[128][128], sub_im[128][128];
            for (int u = 0; u < m_u; u++)
                for (int w = 0; w < m_u; w++) {
                    sub_re[u][w] = M_re[supp[u]][supp[w]];
                    sub_im[u][w] = M_im[supp[u]][supp[w]];
                }
            int base_sgn[128];
            for (int u = 0; u < m_u; u++)
                base_sgn[u] = ((__builtin_popcount(c & u) >> 1) & 1) ? -1 : 1;
            int pair_u[128];
            for (int u = 0; u < m_u; u++) {
                int mask = 0, pidx = 0;
                for (int a = 0; a < k; a++)
                    for (int b = a + 1; b < k; b++) {
                        if (((u >> a) & 1) && ((u >> b) & 1)) mask |= (1 << pidx);
                        pidx++;
                    }
                pair_u[u] = mask;
            }
            int valid_t[128], n_vt = 0;
            for (int t = 0; t < m_u; t++)
                if ((__builtin_popcount(c & t) & 1) == 0) valid_t[n_vt++] = t;
            double mr_t[128][128], mi_t[128][128];
            for (int ti = 0; ti < n_vt; ti++) {
                int t = valid_t[ti];
                for (int u = 0; u < m_u; u++) {
                    mr_t[ti][u] = sub_re[u][u ^ t];
                    mi_t[ti][u] = sub_im[u][u ^ t];
                }
            }
            double fr[128], fi[128];
            int sgn_i[128];
            double sgn[128];
            for (int Q = qs; Q < qe; Q++) {
                for (int u = 0; u < m_u; u++) {
                    int s = (__builtin_popcount(Q & pair_u[u]) & 1) ? -base_sgn[u] : base_sgn[u];
                    sgn_i[u] = s;
                    sgn[u] = (double)s;
                }
                memset(fr, 0, m_u * sizeof(double));
                memset(fi, 0, m_u * sizeof(double));
                for (int ti = 0; ti < n_vt; ti++) {
                    int t = valid_t[ti];
                    double sr = 0.0, si = 0.0;
                    const double* pr = mr_t[ti];
                    const double* pi = mi_t[ti];
                    for (int u = 0; u < m_u; u++) {
                        double p = sgn[u] * sgn[u ^ t];
                        sr += p * pr[u];
                        si += p * pi[u];
                    }
                    fr[t] = sr;
                    fi[t] = si;
                }
                fwht_ri(fr, fi, m_u);
                for (int d = 0; d < m_u; d++) {
                    double av2 = (fr[d] * fr[d] + fi[d] * fi[d]) * inv_mu2;
                    if (av2 > thresh2) {
                        double av = sqrt(av2);
                        if (av > lmax) lmax = av;
                        lnear += mult;
                        lBs.insert(exact_B_tuple_n7(k, supp, sgn_i, c, d));
                    } else if (av2 > lsec * lsec) {
                        lsec = sqrt(av2);
                    }
                }
                ltot += mult * m_u;
            }
        }
        #pragma omp critical
        {
            if (lmax > gmax) gmax = lmax;
            if (lsec > second_max) second_max = lsec;
            total_states += ltot;
            near_count += lnear;
            for (auto& B : lBs) near_Bs.insert(B);
        }
    }
    double dt = omp_get_wtime() - t0;
    assert(total_states == expected_stab_count(7));
    cout << "[n=7] Strict IEEE-754 exhaustive scan completed in " << fixed << setprecision(2) << dt << "s\n";
    cout << "  Total states checked: " << total_states << " (exact |S_7|)\n";
    cout << setprecision(12)
         << "  gmax       = " << gmax << " vs (d*)^7 = " << d7 << "\n"
         << "  second_max = " << second_max << " (spectral gap = " << (d7 - second_max) << ")\n"
         << "  States within 0.01 of (d*)^7: " << near_count
         << ", unique exact integer B-tuples: " << near_Bs.size() << "\n";
    for (auto& B : near_Bs) {
        cout << "    B = (";
        for (int i = 0; i < 8; i++) cout << B[i] << (i == 7 ? ")\n" : ", ");
    }
    assert(near_count == 65536);
    assert(near_Bs.size() == 10);
    assert(d7 - second_max > 29.0);
}

int main(int argc, char** argv) {
    bool do_n56 = false, do_n7 = false;
    string json_path;
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        if (arg == "--n56") do_n56 = true;
        else if (arg == "--n7") do_n7 = true;
        else if (arg == "--all") { do_n56 = true; do_n7 = true; }
        else if (arg == "--json" && i + 1 < argc) json_path = argv[++i];
    }
    if (!do_n56 && !do_n7) do_n56 = true;

    if (do_n56) {
        auto bs5 = extract_exact_orbits_n56(5);
        auto bs6 = extract_exact_orbits_n56(6);
        assert(bs5.size() == 441);
        assert(bs6.size() == 2766);
        if (!json_path.empty()) {
            auto j5 = parse_orbits_from_json(json_path, "n5_orbits");
            auto j6 = parse_orbits_from_json(json_path, "n6_orbits");
            assert(bs5 == j5);
            assert(bs6 == j6);
            cout << "[PASS] Exact regenerated n=5 (441) and n=6 (2766) orbit tables match " << json_path << " identically!\n";
        }
    }
    if (do_n7) {
        run_exhaustive_n7();
    }
    cout << "CPP EXHAUSTIVE VERIFICATION PASSED\n";
    return 0;
}
