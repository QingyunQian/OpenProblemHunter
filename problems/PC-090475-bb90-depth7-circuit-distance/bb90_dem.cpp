// Exact 6-cycle circuit-level DEM builder & OpenMP exact distance certifier
// for [[90, 8, 10]]_2 (and [[72, 12, 6]]_2) bivariate bicycle codes.
// Author: Qingyun Qian
// License: Apache-2.0
//
// Builds the exact circuit-level depolarizing detector error model (6 cycles of
// syndrome extraction with reset, 7 CNOT layers, idle depolarizing on all idle
// wires, and measurement noise) without external dependencies, then runs exact
// branch-and-bound with a sound greedy detector-packing lower bound to certify
// minimum-weight undetectable logical fault sets and their exact multiplicities.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

struct Det {
    uint64_t w[5]; // up to 320 detectors (315 for BB90, 252 for BB72)
    Det() { w[0] = w[1] = w[2] = w[3] = w[4] = 0; }
    bool is_zero() const { return (w[0] | w[1] | w[2] | w[3] | w[4]) == 0; }
    int popcnt() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) +
               __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]) +
               __builtin_popcountll(w[4]);
    }
    void flip(int b) { w[b >> 6] ^= (1ULL << (b & 63)); }
    bool get(int b) const { return (w[b >> 6] >> (b & 63)) & 1ULL; }
    Det operator^(const Det& o) const {
        Det r;
        for (int i = 0; i < 5; i++) r.w[i] = w[i] ^ o.w[i];
        return r;
    }
    void operator^=(const Det& o) {
        for (int i = 0; i < 5; i++) w[i] ^= o.w[i];
    }
    bool operator==(const Det& o) const {
        return w[0] == o.w[0] && w[1] == o.w[1] && w[2] == o.w[2] && w[3] == o.w[3] && w[4] == o.w[4];
    }
    bool operator<(const Det& o) const {
        for (int i = 0; i < 5; i++) if (w[i] != o.w[i]) return w[i] < o.w[i];
        return false;
    }
    uint64_t hash64() const {
        uint64_t h = w[0] * 0x9e3779b97f4a7c15ULL;
        h ^= (w[1] + 0xbf58476d1ce4e5b9ULL) * 0x94d049bb133111ebULL;
        h ^= (w[2] * 0x9e3779b97f4a7c15ULL) >> 7;
        h ^= (w[3] * 0xbf58476d1ce4e5b9ULL) << 11;
        h ^= w[4] * 0x94d049bb133111ebULL;
        h ^= h >> 30;
        h *= 0xbf58476d1ce4e5b9ULL;
        h ^= h >> 27;
        h *= 0x94d049bb133111ebULL;
        h ^= h >> 31;
        return h;
    }
};

struct CodeSpec {
    string name;
    int l, m, N, n_data;
    vector<pair<int, int>> A, B;
    vector<array<int, 6>> x_terms, z_terms;
    vector<array<uint64_t, 2>> HX, HZ;
    vector<array<uint64_t, 2>> LX, LZ;
    int k;
};

static int cell_idx(int i, int j, int l, int m) {
    return ((i % l + l) % l) * m + ((j % m + m) % m);
}

static vector<array<uint64_t, 2>> gf2_nullspace(const vector<array<uint64_t, 2>>& M, int ncols) {
    auto A = M;
    int rows = A.size();
    vector<int> piv_col;
    vector<bool> is_piv(ncols, false);
    int r = 0;
    for (int c = 0; c < ncols; c++) {
        int piv = -1;
        for (int i = r; i < rows; i++) {
            if ((A[i][c >> 6] >> (c & 63)) & 1ULL) { piv = i; break; }
        }
        if (piv == -1) continue;
        swap(A[r], A[piv]);
        for (int i = 0; i < rows; i++) {
            if (i != r && ((A[i][c >> 6] >> (c & 63)) & 1ULL)) {
                A[i][0] ^= A[r][0];
                A[i][1] ^= A[r][1];
            }
        }
        piv_col.push_back(c);
        is_piv[c] = true;
        r++;
    }
    vector<array<uint64_t, 2>> ns;
    for (int c = 0; c < ncols; c++) {
        if (is_piv[c]) continue;
        array<uint64_t, 2> v = {0, 0};
        v[c >> 6] |= (1ULL << (c & 63));
        for (int i = 0; i < r; i++) {
            if ((A[i][c >> 6] >> (c & 63)) & 1ULL) {
                int p = piv_col[i];
                v[p >> 6] |= (1ULL << (p & 63));
            }
        }
        ns.push_back(v);
    }
    return ns;
}

static vector<array<uint64_t, 2>> gf2_quotient(const vector<array<uint64_t, 2>>& V,
                                               const vector<array<uint64_t, 2>>& U) {
    vector<array<uint64_t, 2>> basis;
    vector<int> pivs;
    auto insert = [&](array<uint64_t, 2> v) -> bool {
        for (size_t i = 0; i < basis.size(); i++) {
            int p = pivs[i];
            if ((v[p >> 6] >> (p & 63)) & 1ULL) {
                v[0] ^= basis[i][0];
                v[1] ^= basis[i][1];
            }
        }
        int p = -1;
        if (v[0]) p = __builtin_ctzll(v[0]);
        else if (v[1]) p = 64 + __builtin_ctzll(v[1]);
        if (p == -1) return false;
        basis.push_back(v);
        pivs.push_back(p);
        return true;
    };
    for (auto u : U) insert(u);
    vector<array<uint64_t, 2>> q;
    for (auto v : V) {
        if (insert(v)) q.push_back(v);
    }
    return q;
}

static CodeSpec build_code(const string& inst) {
    CodeSpec C;
    C.name = inst;
    if (inst == "bb90-d7") {
        C.l = 15; C.m = 3;
        C.A = {{9, 0}, {0, 1}, {0, 2}};
        C.B = {{0, 0}, {2, 0}, {7, 0}};
    } else if (inst == "bb72-d7") {
        C.l = 6; C.m = 6;
        C.A = {{3, 0}, {0, 1}, {0, 2}};
        C.B = {{0, 3}, {1, 0}, {2, 0}};
    } else {
        throw runtime_error("Unknown instance: " + inst);
    }
    C.N = C.l * C.m;
    C.n_data = 2 * C.N;
    C.x_terms.resize(C.N);
    C.z_terms.resize(C.N);
    C.HX.assign(C.N, {0, 0});
    C.HZ.assign(C.N, {0, 0});
    for (int i = 0; i < C.l; i++) {
        for (int j = 0; j < C.m; j++) {
            int c = i * C.m + j;
            for (int t = 0; t < 3; t++) {
                int qL = cell_idx(i + C.A[t].first, j + C.A[t].second, C.l, C.m);
                int qR = C.N + cell_idx(i + C.B[t].first, j + C.B[t].second, C.l, C.m);
                C.x_terms[c][t] = qL;
                C.x_terms[c][3 + t] = qR;
                int zL = cell_idx(i - C.B[t].first, j - C.B[t].second, C.l, C.m);
                int zR = C.N + cell_idx(i - C.A[t].first, j - C.A[t].second, C.l, C.m);
                C.z_terms[c][t] = zL;
                C.z_terms[c][3 + t] = zR;
            }
            for (int t = 0; t < 6; t++) {
                int qx = C.x_terms[c][t];
                C.HX[c][qx >> 6] ^= (1ULL << (qx & 63));
                int qz = C.z_terms[c][t];
                C.HZ[c][qz >> 6] ^= (1ULL << (qz & 63));
            }
        }
    }
    auto kerHX = gf2_nullspace(C.HX, C.n_data);
    auto kerHZ = gf2_nullspace(C.HZ, C.n_data);
    C.LZ = gf2_quotient(kerHX, C.HZ);
    C.LX = gf2_quotient(kerHZ, C.HX);
    C.k = C.LZ.size();
    assert((int)C.LX.size() == C.k);
    return C;
}

struct Col {
    Det det;
    uint16_t obs;
    int deg;
    array<uint64_t, 2> final_data;
    string desc;
};

static vector<Col> build_dem(const CodeSpec& C,
                             const vector<array<int, 6>>& sx,
                             const vector<array<int, 6>>& sz,
                             char basis,
                             int cycles = 6,
                             bool record_desc = false) {
    int N = C.N;
    int n_data = C.n_data;
    vector<vector<pair<int, int>>> layer_cnots(7);
    vector<vector<uint8_t>> active(7, vector<uint8_t>(4 * N, 0));
    for (int c = 0; c < N; c++) {
        int az = 2 * N + c;
        int ax = 3 * N + c;
        for (int t = 0; t < 6; t++) {
            int lx = sx[c][t], qx = C.x_terms[c][t];
            layer_cnots[lx].push_back({ax, qx});
            assert(!active[lx][ax] && !active[lx][qx]);
            active[lx][ax] = active[lx][qx] = 1;
            int lz = sz[c][t], qz = C.z_terms[c][t];
            layer_cnots[lz].push_back({qz, az});
            assert(!active[lz][qz] && !active[lz][az]);
            active[lz][qz] = active[lz][az] = 1;
        }
    }

    bool isZ = (basis == 'Z');
    const auto& H_mem = isZ ? C.HZ : C.HX;
    const auto& L_mem = isZ ? C.LZ : C.LX;
    int anc_mem_off = isZ ? (2 * N) : (3 * N);

    auto wname = [&](int w) -> string {
        if (w < 2 * N) return "D" + to_string(w);
        if (w < 3 * N) return "Z" + to_string(w - 2 * N);
        return "X" + to_string(w - 3 * N);
    };

    map<pair<Det, uint16_t>, Col> seen;
    vector<uint8_t> st(4 * N);
    vector<uint8_t> prev_m(N), cur_m(N);

    auto propagate_from = [&](int start_cyc, int after_lay, const vector<int>& flipped_wires, const string& desc) {
        fill(st.begin(), st.end(), 0);
        for (int w : flipped_wires) st[w] ^= 1;
        fill(prev_m.begin(), prev_m.end(), 0);
        Det det;
        for (int cyc = start_cyc; cyc < cycles; cyc++) {
            int l0 = (cyc == start_cyc) ? (after_lay + 1) : 0;
            if (cyc > start_cyc) {
                for (int c = 0; c < N; c++) {
                    st[2 * N + c] = 0;
                    st[3 * N + c] = 0;
                }
            }
            for (int lay = l0; lay < 7; lay++) {
                if (isZ) {
                    for (auto [ctrl, targ] : layer_cnots[lay]) st[targ] ^= st[ctrl];
                } else {
                    for (auto [ctrl, targ] : layer_cnots[lay]) st[ctrl] ^= st[targ];
                }
            }
            for (int c = 0; c < N; c++) {
                cur_m[c] = st[anc_mem_off + c];
                if (cyc == 0) {
                    if (cur_m[c]) det.flip(c);
                } else {
                    if (cur_m[c] ^ prev_m[c]) det.flip(cyc * N + c);
                }
                prev_m[c] = cur_m[c];
            }
        }
        array<uint64_t, 2> dmask = {0, 0};
        for (int q = 0; q < n_data; q++) if (st[q]) dmask[q >> 6] |= (1ULL << (q & 63));
        for (int c = 0; c < N; c++) {
            int par = (__builtin_popcountll(H_mem[c][0] & dmask[0]) +
                       __builtin_popcountll(H_mem[c][1] & dmask[1])) & 1;
            if (par ^ prev_m[c]) det.flip(cycles * N + c);
        }
        uint16_t obs = 0;
        for (int j = 0; j < C.k; j++) {
            int par = (__builtin_popcountll(L_mem[j][0] & dmask[0]) +
                       __builtin_popcountll(L_mem[j][1] & dmask[1])) & 1;
            if (par) obs |= (1U << j);
        }
        if (!det.is_zero() || obs != 0) {
            auto key = make_pair(det, obs);
            auto it = seen.find(key);
            if (it == seen.end()) {
                seen.emplace(key, Col{det, obs, det.popcnt(), dmask, desc});
            }
        }
    };

    for (int cyc = 0; cyc < cycles; cyc++) {
        for (int c = 0; c < N; c++)
            propagate_from(cyc, -1, {anc_mem_off + c}, record_desc ? ("cyc" + to_string(cyc) + ":rst_" + wname(anc_mem_off + c)) : "");
        for (int q = 0; q < n_data; q++)
            propagate_from(cyc, -1, {q}, record_desc ? ("cyc" + to_string(cyc) + ":rst_" + wname(q)) : "");
        for (int lay = 0; lay < 7; lay++) {
            for (auto [ctrl, targ] : layer_cnots[lay]) {
                string gn = record_desc ? ("cyc" + to_string(cyc) + ":L" + to_string(lay) + ":CNOT(" + wname(ctrl) + "," + wname(targ) + ")") : "";
                propagate_from(cyc, lay, {ctrl}, record_desc ? (gn + "[ctrl]") : "");
                propagate_from(cyc, lay, {targ}, record_desc ? (gn + "[targ]") : "");
                propagate_from(cyc, lay, {ctrl, targ}, record_desc ? (gn + "[both]") : "");
            }
            for (int w = 0; w < 4 * N; w++) {
                if (!active[lay][w]) {
                    propagate_from(cyc, lay, {w}, record_desc ? ("cyc" + to_string(cyc) + ":L" + to_string(lay) + ":idle(" + wname(w) + ")") : "");
                }
            }
        }
        for (int c = 0; c < N; c++)
            propagate_from(cyc, 6, {anc_mem_off + c}, record_desc ? ("cyc" + to_string(cyc) + ":meas_" + wname(anc_mem_off + c)) : "");
        for (int q = 0; q < n_data; q++)
            propagate_from(cyc, 6, {q}, record_desc ? ("cyc" + to_string(cyc) + ":meas_" + wname(q)) : "");
    }

    vector<Col> cols;
    cols.reserve(seen.size());
    for (auto& [k, v] : seen) cols.push_back(std::move(v));
    return cols;
}

struct ExactSearch {
    int n_det;
    int M;
    vector<Col> cols;
    vector<vector<int>> det_cols;
    vector<Det> adj;
    int max_deg;
    struct Bucket { Det det; vector<int> ids; };
    vector<Bucket> htab;
    uint64_t hmask;

    void init(const vector<Col>& cs, int nd) {
        cols = cs;
        n_det = nd;
        M = cols.size();
        det_cols.assign(n_det, {});
        adj.assign(n_det, Det());
        max_deg = 0;
        for (int i = 0; i < M; i++) {
            max_deg = max(max_deg, cols[i].deg);
            for (int w = 0; w < 5; w++) {
                uint64_t x = cols[i].det.w[w];
                while (x) {
                    int b = (w << 6) + __builtin_ctzll(x);
                    det_cols[b].push_back(i);
                    for (int k = 0; k < 5; k++) adj[b].w[k] |= cols[i].det.w[k];
                    x &= x - 1;
                }
            }
        }
        size_t sz = 1;
        while (sz < (size_t)M * 4) sz <<= 1;
        htab.assign(sz, Bucket());
        hmask = sz - 1;
        for (int i = 0; i < M; i++) {
            uint64_t h = cols[i].det.hash64() & hmask;
            while (!htab[h].ids.empty() && !(htab[h].det == cols[i].det)) h = (h + 1) & hmask;
            htab[h].det = cols[i].det;
            htab[h].ids.push_back(i);
        }
    }

    inline const vector<int>* lookup(const Det& d) const {
        uint64_t h = d.hash64() & hmask;
        while (!htab[h].ids.empty()) {
            if (htab[h].det == d) return &htab[h].ids;
            h = (h + 1) & hmask;
        }
        return nullptr;
    }

    struct WorkerState {
        vector<uint8_t> forb;
        vector<int> trail;
        uint64_t sols = 0;
        uint64_t nodes = 0;
        vector<int> sample;
        vector<int> cur_pick;
        bool stop_at_first = false;
    };

    inline bool packing_prune(const Det& cur, int rem) const {
        Det r = cur;
        int pack = 0;
        for (int w = 0; w < 5; w++) {
            while (r.w[w]) {
                int b = (w << 6) + __builtin_ctzll(r.w[w]);
                pack++;
                if (pack > rem) return true;
                for (int k = 0; k < 5; k++) r.w[k] &= ~adj[b].w[k];
            }
        }
        return false;
    }

    void dfs(const Det& cur, uint16_t obs, int rem, int min_id, WorkerState& ws) const {
        ws.nodes++;
        if (rem == 1) {
            const auto* ids = lookup(cur);
            if (!ids) return;
            for (int c : *ids) {
                if (c > min_id && !ws.forb[c] && (obs ^ cols[c].obs) != 0) {
                    ws.sols++;
                    if (ws.sample.empty()) {
                        ws.sample = ws.cur_pick;
                        ws.sample.push_back(c);
                    }
                    if (ws.stop_at_first) return;
                }
            }
            return;
        }
        int pc = cur.popcnt();
        if (pc == 0) return;
        if (pc > rem * max_deg) return;
        if (rem >= 2 && pc > rem && packing_prune(cur, rem)) return;

        int best_d = -1, best_cnt = 1e9;
        for (int w = 0; w < 5; w++) {
            uint64_t x = cur.w[w];
            while (x) {
                int b = (w << 6) + __builtin_ctzll(x);
                int cnt = 0;
                for (int c : det_cols[b]) {
                    if (c > min_id && !ws.forb[c]) cnt++;
                }
                if (cnt == 0) return;
                if (cnt < best_cnt) {
                    best_cnt = cnt;
                    best_d = b;
                    if (cnt == 1) goto found_d;
                }
                x &= x - 1;
            }
        }
    found_d:
        size_t mark = ws.trail.size();
        for (int c : det_cols[best_d]) {
            if (c <= min_id || ws.forb[c]) continue;
            ws.forb[c] = 1;
            ws.trail.push_back(c);
            ws.cur_pick.push_back(c);
            dfs(cur ^ cols[c].det, obs ^ cols[c].obs, rem - 1, min_id, ws);
            ws.cur_pick.pop_back();
            if (ws.stop_at_first && ws.sols > 0) break;
        }
        while (ws.trail.size() > mark) {
            ws.forb[ws.trail.back()] = 0;
            ws.trail.pop_back();
        }
    }

    pair<uint64_t, vector<int>> search_weight(int w, bool count_all, int n_threads) const {
        if (w == 1) {
            uint64_t cnt = 0;
            vector<int> samp;
            for (int i = 0; i < M; i++) {
                if (cols[i].det.is_zero() && cols[i].obs != 0) {
                    cnt++;
                    if (samp.empty()) samp = {i};
                }
            }
            return {cnt, samp};
        }
        uint64_t total_sols = 0;
        vector<int> global_sample;
        atomic<bool> found_any(false);

        #pragma omp parallel num_threads(n_threads)
        {
            WorkerState ws;
            ws.forb.assign(M, 0);
            ws.trail.reserve(M);
            ws.cur_pick.reserve(w);
            ws.stop_at_first = !count_all;

            #pragma omp for schedule(dynamic, 4)
            for (int r = 0; r < M; r++) {
                if (!count_all && found_any.load(memory_order_relaxed)) continue;
                if (cols[r].det.is_zero()) continue;
                ws.cur_pick.clear();
                ws.cur_pick.push_back(r);
                dfs(cols[r].det, cols[r].obs, w - 1, r, ws);
                if (ws.sols > 0 && !count_all) found_any.store(true, memory_order_relaxed);
            }
            #pragma omp critical
            {
                total_sols += ws.sols;
                if (global_sample.empty() && !ws.sample.empty()) global_sample = ws.sample;
            }
        }
        return {total_sols, global_sample};
    }
};

static void load_json_schedule(const string& spec, string& inst,
                               vector<array<int, 6>>& sx, vector<array<int, 6>>& sz) {
    string path = spec, subkey;
    auto colon = spec.rfind(':');
    if (colon != string::npos && colon > 1) {
        path = spec.substr(0, colon);
        subkey = spec.substr(colon + 1);
    }
    ifstream f(path);
    if (!f) throw runtime_error("cannot open JSON: " + path);
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    size_t base = 0;
    if (!subkey.empty()) {
        base = s.find("\"" + subkey + "\"");
        if (base == string::npos) throw runtime_error("subkey not found: " + subkey);
    }
    auto p = s.find("\"instance\"", base);
    auto q1 = s.find('"', s.find(':', p) + 1);
    auto q2 = s.find('"', q1 + 1);
    inst = s.substr(q1 + 1, q2 - q1 - 1);
    auto parse_mat = [&](const string& key) {
        auto pos = s.find("\"" + key + "\"", base);
        pos = s.find('[', pos) + 1;
        vector<array<int, 6>> mat;
        while (pos < s.size()) {
            while (pos < s.size() && (isspace((unsigned char)s[pos]) || s[pos] == ',')) pos++;
            if (s[pos] == ']') break;
            assert(s[pos] == '[');
            pos++;
            array<int, 6> row;
            for (int i = 0; i < 6; i++) {
                while (pos < s.size() && !isdigit((unsigned char)s[pos])) pos++;
                int v = 0;
                while (pos < s.size() && isdigit((unsigned char)s[pos])) { v = v * 10 + (s[pos] - '0'); pos++; }
                row[i] = v;
            }
            pos = s.find(']', pos) + 1;
            mat.push_back(row);
        }
        return mat;
    };
    sx = parse_mat("sx");
    sz = parse_mat("sz");
}

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Usage: bb90_dem <ibm|cgp|bb72-ibm|path.json[:subkey]> [max_w=9] [count_all=1] [threads=40] [--dump]\n";
        return 1;
    }
    string arg = argv[1];
    int max_w = (argc >= 3) ? stoi(argv[2]) : 9;
    bool count_all = (argc >= 4) ? (stoi(argv[3]) != 0) : true;
    int threads = (argc >= 5) ? stoi(argv[4]) : 40;
    bool dump_sample = (argc >= 6 && string(argv[5]) == "--dump");

    string inst = "bb90-d7";
    vector<array<int, 6>> sx, sz;
    if (arg == "ibm") {
        sx.assign(45, {5, 1, 6, 3, 2, 4});
        sz.assign(45, {2, 3, 4, 0, 5, 1});
    } else if (arg == "cgp") {
        sx.assign(45, {1, 3, 5, 6, 0, 2});
        sz.assign(45, {0, 6, 4, 3, 5, 1});
    } else if (arg == "bb72-ibm") {
        inst = "bb72-d7";
        sx.assign(36, {5, 1, 6, 3, 2, 4});
        sz.assign(36, {2, 3, 4, 0, 5, 1});
    } else {
        load_json_schedule(arg, inst, sx, sz);
    }

    auto C = build_code(inst);
    cout << "Schedule " << arg << " (" << inst << ", N=" << C.N << ", k=" << C.k << ", threads=" << threads << ")" << endl;
    for (char basis : {'Z', 'X'}) {
        double t0 = omp_get_wtime();
        auto cols = build_dem(C, sx, sz, basis, 6, dump_sample);
        int n_det = 7 * C.N;
        ExactSearch es;
        es.init(cols, n_det);
        cout << "  Basis " << basis << ": " << n_det << " detectors, " << cols.size()
             << " merged columns (max_deg=" << es.max_deg << ")" << endl;
        int found_d = -1;
        uint64_t found_cnt = 0;
        vector<int> found_samp;
        for (int w = 1; w <= max_w; w++) {
            double tw0 = omp_get_wtime();
            auto [cnt, samp] = es.search_weight(w, count_all, threads);
            double tw1 = omp_get_wtime();
            cout << "    w=" << w << ": count=" << cnt << " (" << fixed << setprecision(2) << (tw1 - tw0) << "s)" << endl;
            if (cnt > 0) {
                found_d = w;
                found_cnt = cnt;
                found_samp = samp;
                Det d; uint16_t ob = 0;
                for (int id : samp) { d ^= cols[id].det; ob ^= cols[id].obs; }
                assert(d.is_zero() && ob != 0);
                break;
            }
        }
        double t1 = omp_get_wtime();
        if (found_d > 0) {
            cout << "  => Basis " << basis << " CERTIFIED d_" << basis << " = " << found_d
                 << " (count=" << found_cnt << ", total " << (t1 - t0) << "s)" << endl;
            if (dump_sample) {
                array<uint64_t, 2> totd = {0, 0};
                cout << "     Sample weight-" << found_d << " fault set:" << endl;
                for (int id : found_samp) {
                    totd[0] ^= cols[id].final_data[0];
                    totd[1] ^= cols[id].final_data[1];
                    int fw = __builtin_popcountll(cols[id].final_data[0]) + __builtin_popcountll(cols[id].final_data[1]);
                    cout << "       - " << cols[id].desc << " (det_deg=" << cols[id].deg << ", data_wt=" << fw << ")" << endl;
                }
                int lw = __builtin_popcountll(totd[0]) + __builtin_popcountll(totd[1]);
                cout << "     => Final logical residue weight = " << lw << endl;
            }
        } else {
            cout << "  => Basis " << basis << " CERTIFIED d_" << basis << " >= " << (max_w + 1)
                 << " (total " << (t1 - t0) << "s)" << endl;
        }
    }
    return 0;
}
