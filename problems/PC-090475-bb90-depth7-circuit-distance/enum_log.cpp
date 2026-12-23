// Exhaustive low-weight logical enumerator for the [[90, 8, 10]]_2 bivariate bicycle code.
// Author: Qingyun Qian
// License: Apache-2.0
//
// Proves by exact backtracking over Z_15 x Z_3 translation representatives that:
//   - rank(H_X) = rank(H_Z) = 41 (so k = 8),
//   - there are 0 X-logicals of weight <= 9 (certifying d_code = 10),
//   - there are exactly 558 distinct X-logicals of weight 10 (and 0 of weight 11),
//   - optionally verifies exact match against words.txt when passed on the command line.
#include <bits/stdc++.h>
using namespace std;

using u128 = __uint128_t;
inline int popcnt128(u128 x) {
    return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64));
}
inline int ctz128(u128 x) {
    uint64_t lo = (uint64_t)x;
    if (lo) return __builtin_ctzll(lo);
    return 64 + __builtin_ctzll((uint64_t)(x >> 64));
}

static const int A_OFF[3] = {27, 1, 2};
static const int B_OFF[3] = {0, 6, 21};
inline int addc(int q, int u) { return ((q / 3 + u / 3) % 15) * 3 + (q + u) % 3; }
inline int invc(int q) { return ((15 - (q / 3)) % 15) * 3 + (3 - (q % 3)) % 3; }
inline int trq(int q, int u) { return (q / 45) * 45 + addc(q % 45, u); }

u128 HX[45], HZ[45];
uint64_t colZ[90];
u128 piv[90];
bool has_piv[90];

u128 reduce_hx(u128 w) {
    while (w) {
        int b = ctz128(w);
        if (!has_piv[b]) return w;
        w ^= piv[b];
    }
    return 0;
}

vector<u128> found;
void dfs(u128 w, uint64_t s, u128 forbid, int rem) {
    if (s == 0) {
        if (reduce_hx(w) != 0) found.push_back(w);
        return;
    }
    int pc = __builtin_popcountll(s);
    if (pc > 3 * rem) return;
    int z = __builtin_ctzll(s);
    u128 u = HZ[z] & ~forbid;
    while (u) {
        int q = ctz128(u);
        u128 bit = (u128)1 << q;
        forbid |= bit;
        u ^= bit;
        dfs(w | bit, s ^ colZ[q], forbid, rem - 1);
    }
}

static u128 parse_dec_u128(const string& s) {
    u128 v = 0;
    for (char ch : s) {
        if (ch >= '0' && ch <= '9') v = v * 10 + (unsigned)(ch - '0');
    }
    return v;
}

int main(int argc, char** argv) {
    int xs[6], zs[6];
    for (int i = 0; i < 3; i++) { xs[i] = A_OFF[i]; xs[3 + i] = 45 + B_OFF[i]; }
    for (int i = 0; i < 3; i++) { zs[i] = invc(B_OFF[i]); zs[3 + i] = 45 + invc(A_OFF[i]); }
    for (int u = 0; u < 45; u++) {
        HX[u] = HZ[u] = 0;
        for (int i = 0; i < 6; i++) {
            HX[u] |= (u128)1 << trq(xs[i], u);
            HZ[u] |= (u128)1 << trq(zs[i], u);
        }
    }
    for (int q = 0; q < 90; q++) {
        colZ[q] = 0;
        for (int z = 0; z < 45; z++)
            if ((HZ[z] >> q) & 1) colZ[q] |= (1ULL << z);
    }
    memset(has_piv, 0, sizeof(has_piv));
    int rk = 0;
    for (int u = 0; u < 45; u++) {
        u128 w = reduce_hx(HX[u]);
        if (w) { int b = ctz128(w); piv[b] = w; has_piv[b] = true; rk++; }
    }
    cout << "rank(H_X) = " << rk << " (k = " << (90 - 2 * rk) << ")" << endl;
    assert(rk == 41);

    // Every non-zero X-logical has at least one L or R qubit; by Z_15 x Z_3 translation invariance,
    // some translate contains qubit 0 (in L) or qubit 45 (in R).
    found.clear();
    for (int q : {0, 45}) {
        dfs((u128)1 << q, colZ[q], (u128)1 << q, 10); // finds ALL logicals of weight <= 11!
    }
    map<int, vector<u128>> by_w;
    for (u128 w : found) {
        int wt = popcnt128(w);
        for (int u = 0; u < 45; u++) {
            u128 tw = 0, tmp = w;
            while (tmp) {
                int q = ctz128(tmp);
                tmp ^= (u128)1 << q;
                tw |= (u128)1 << trq(q, u);
            }
            by_w[wt].push_back(tw);
        }
    }
    for (int wt = 1; wt <= 11; wt++) {
        auto& v = by_w[wt];
        sort(v.begin(), v.end());
        v.erase(unique(v.begin(), v.end()), v.end());
        cout << "Weight " << setw(2) << wt << " distinct X-logicals: " << v.size() << endl;
    }
    for (int wt = 1; wt <= 9; wt++) assert(by_w[wt].empty());
    assert(by_w[10].size() == 558);
    assert(by_w[11].empty());

    // Print overlap breakdown of the 558 weight-10 X-logicals with reference check X_0
    map<int, map<int, int>> ov;
    for (u128 w : by_w[10]) {
        int m = 0;
        for (int i = 0; i < 6; i++) if ((w >> xs[i]) & 1) m |= (1 << i);
        ov[__builtin_popcount(m)][m]++;
    }
    cout << "Overlap distribution of 558 weight-10 X-logicals with X_0:" << endl;
    for (auto& [sz, mp] : ov) {
        int tot = 0; for (auto& [k, v] : mp) tot += v;
        cout << "  |W cap X_0| = " << sz << ": " << mp.size() << " subsets, total = " << tot << endl;
    }

    if (argc >= 2) {
        ifstream fin(argv[1]);
        assert(bool(fin));
        vector<u128> file_words;
        string line;
        while (getline(fin, line)) {
            if (line.empty()) continue;
            file_words.push_back(parse_dec_u128(line));
        }
        sort(file_words.begin(), file_words.end());
        file_words.erase(unique(file_words.begin(), file_words.end()), file_words.end());
        assert(file_words == by_w[10]);
        cout << "VERIFIED: " << argv[1] << " matches all 558 weight-10 X-logicals identically!" << endl;
    }
    return 0;
}
