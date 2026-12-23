// Exact, self-contained C++17 exhaustive generator and integer-certified verifier
// for PC-90548 (Orders n = 3..10, all 11,989,762 connected unlabeled simple graphs).
// Zero external libraries required: pure C++17 + OpenMP + exact arbitrary-precision BigInt.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <omp.h>
#include <random>
#include <vector>

static constexpr int MAXN = 12;

// ============================================================================
// 1. Exact Arbitrary-Precision Signed Integer (base 2^32, stack-fast)
// ============================================================================
struct BigInt {
    int sign = 0; // -1, 0, +1
    std::vector<uint32_t> d;

    BigInt() = default;
    BigInt(int64_t v) {
        if (v == 0) { sign = 0; return; }
        uint64_t uv;
        if (v < 0) { sign = -1; uv = (uint64_t)(-(v + 1)) + 1ULL; }
        else { sign = 1; uv = (uint64_t)v; }
        while (uv) { d.push_back((uint32_t)(uv & 0xFFFFFFFFULL)); uv >>= 32; }
    }

    bool is_zero() const { return sign == 0; }
    void trim() {
        while (!d.empty() && d.back() == 0) d.pop_back();
        if (d.empty()) sign = 0;
    }
    void negate() { sign = -sign; }

    static int cmp_abs(const BigInt& a, const BigInt& b) {
        if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
        for (int i = (int)a.d.size() - 1; i >= 0; --i)
            if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
        return 0;
    }

    static BigInt add_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        size_t n = std::max(a.d.size(), b.d.size());
        r.d.resize(n);
        uint64_t carry = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t s = carry + (i < a.d.size() ? a.d[i] : 0) + (i < b.d.size() ? b.d[i] : 0);
            r.d[i] = (uint32_t)(s & 0xFFFFFFFFULL);
            carry = s >> 32;
        }
        if (carry) r.d.push_back((uint32_t)carry);
        r.sign = r.d.empty() ? 0 : 1;
        r.trim();
        return r;
    }

    // Assumes |a| >= |b|
    static BigInt sub_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        r.d.resize(a.d.size());
        int64_t borrow = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            int64_t diff = (int64_t)a.d[i] - (i < b.d.size() ? (int64_t)b.d[i] : 0) - borrow;
            if (diff < 0) { diff += (1LL << 32); borrow = 1; }
            else borrow = 0;
            r.d[i] = (uint32_t)diff;
        }
        r.sign = 1;
        r.trim();
        return r;
    }

    BigInt operator-() const {
        BigInt r = *this;
        r.sign = -r.sign;
        return r;
    }

    BigInt operator+(const BigInt& o) const {
        if (sign == 0) return o;
        if (o.sign == 0) return *this;
        if (sign == o.sign) {
            BigInt r = add_abs(*this, o);
            r.sign = sign;
            return r;
        }
        int c = cmp_abs(*this, o);
        if (c == 0) return BigInt(0);
        if (c > 0) { BigInt r = sub_abs(*this, o); r.sign = sign; return r; }
        BigInt r = sub_abs(o, *this); r.sign = o.sign; return r;
    }

    BigInt operator-(const BigInt& o) const { return *this + (-o); }

    BigInt operator*(const BigInt& o) const {
        if (sign == 0 || o.sign == 0) return BigInt(0);
        BigInt r;
        r.d.assign(d.size() + o.d.size(), 0);
        for (size_t i = 0; i < d.size(); ++i) {
            uint64_t carry = 0, ai = d[i];
            for (size_t j = 0; j < o.d.size(); ++j) {
                uint64_t cur = r.d[i + j] + ai * o.d[j] + carry;
                r.d[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
                carry = cur >> 32;
            }
            size_t k = i + o.d.size();
            while (carry) {
                uint64_t cur = r.d[k] + carry;
                r.d[k] = (uint32_t)(cur & 0xFFFFFFFFULL);
                carry = cur >> 32;
                ++k;
            }
        }
        r.sign = sign * o.sign;
        r.trim();
        return r;
    }

    // Unsigned division: |a| = q * |b| + r, 0 <= r < |b|
    static void divmod_abs(const BigInt& a, const BigInt& b, BigInt& q, BigInt& r) {
        assert(b.sign != 0);
        int c = cmp_abs(a, b);
        if (c < 0) { q = BigInt(0); r = a; r.sign = a.sign ? 1 : 0; return; }
        if (c == 0) { q = BigInt(1); r = BigInt(0); return; }
        if (b.d.size() == 1) {
            uint64_t bv = b.d[0];
            q.d.assign(a.d.size(), 0);
            uint64_t rem = 0;
            for (int i = (int)a.d.size() - 1; i >= 0; --i) {
                uint64_t cur = (rem << 32) | a.d[i];
                q.d[i] = (uint32_t)(cur / bv);
                rem = cur % bv;
            }
            q.sign = 1; q.trim();
            r = BigInt((int64_t)rem);
            return;
        }
        // Knuth Algorithm D (base 2^32)
        size_t n = b.d.size();
        size_t m = a.d.size() - n;
        uint32_t shift = 0;
        uint32_t top = b.d[n - 1];
        while ((top & 0x80000000U) == 0) { top <<= 1; ++shift; }
        std::vector<uint32_t> vn(n), un(a.d.size() + 1, 0);
        if (shift == 0) {
            vn = b.d;
            for (size_t i = 0; i < a.d.size(); ++i) un[i] = a.d[i];
        } else {
            uint32_t carry = 0;
            for (size_t i = 0; i < n; ++i) {
                vn[i] = (b.d[i] << shift) | carry;
                carry = b.d[i] >> (32 - shift);
            }
            carry = 0;
            for (size_t i = 0; i < a.d.size(); ++i) {
                un[i] = (a.d[i] << shift) | carry;
                carry = a.d[i] >> (32 - shift);
            }
            un[a.d.size()] = carry;
        }
        q.d.assign(m + 1, 0);
        const uint64_t BASE = 1ULL << 32;
        for (int j = (int)m; j >= 0; --j) {
            uint64_t num = ((uint64_t)un[j + n] << 32) | un[j + n - 1];
            uint64_t qhat = num / vn[n - 1];
            uint64_t rhat = num % vn[n - 1];
            while (qhat >= BASE || (qhat * vn[n - 2] > ((rhat << 32) | un[j + n - 2]))) {
                --qhat;
                rhat += vn[n - 1];
                if (rhat >= BASE) break;
            }
            // un[j..j+n] -= qhat * vn[0..n-1]
            int64_t borrow = 0;
            for (size_t i = 0; i < n; ++i) {
                uint64_t p = qhat * vn[i];
                int64_t t = (int64_t)un[j + i] - (int64_t)(p & 0xFFFFFFFFULL) - borrow;
                un[j + i] = (uint32_t)t;
                borrow = (int64_t)(p >> 32) - (t >> 32);
            }
            int64_t t = (int64_t)un[j + n] - borrow;
            un[j + n] = (uint32_t)t;
            if (t < 0) {
                --qhat;
                uint64_t carry = 0;
                for (size_t i = 0; i < n; ++i) {
                    uint64_t s = (uint64_t)un[j + i] + vn[i] + carry;
                    un[j + i] = (uint32_t)s;
                    carry = s >> 32;
                }
                un[j + n] += (uint32_t)carry;
            }
            q.d[j] = (uint32_t)qhat;
        }
        q.sign = 1; q.trim();
        r.d.assign(n, 0);
        if (shift == 0) {
            for (size_t i = 0; i < n; ++i) r.d[i] = un[i];
        } else {
            for (size_t i = 0; i < n; ++i) {
                uint32_t hi = (i + 1 < n) ? (un[i + 1] << (32 - shift)) : 0;
                r.d[i] = (un[i] >> shift) | hi;
            }
        }
        r.sign = 1; r.trim();
    }

    static BigInt divexact(const BigInt& a, const BigInt& b) {
        if (a.sign == 0) return BigInt(0);
        BigInt q, r;
        divmod_abs(a, b, q, r);
        if (!r.is_zero()) {
            fprintf(stderr, "FATAL: divexact non-zero remainder!\n");
            std::abort();
        }
        q.sign = a.sign * b.sign;
        q.trim();
        return q;
    }

    static BigInt gcd(BigInt a, BigInt b) {
        a.sign = a.sign ? 1 : 0;
        b.sign = b.sign ? 1 : 0;
        while (!b.is_zero()) {
            BigInt q, r;
            divmod_abs(a, b, q, r);
            a = std::move(b);
            b = std::move(r);
        }
        return a;
    }

    bool operator==(const BigInt& o) const { return sign == o.sign && d == o.d; }
    bool operator!=(const BigInt& o) const { return !(*this == o); }
    bool operator<(const BigInt& o) const {
        if (sign != o.sign) return sign < o.sign;
        if (sign == 0) return false;
        return sign > 0 ? (cmp_abs(*this, o) < 0) : (cmp_abs(*this, o) > 0);
    }
    bool operator>=(const BigInt& o) const { return !(*this < o); }
    bool operator<=(const BigInt& o) const { return !(o < *this); }
    bool operator>(const BigInt& o) const { return o < *this; }
};

// ============================================================================
// 2. Exact Graph Enumeration + Individualization-Refinement Canonicalization
// ============================================================================
static inline uint64_t encode_graph(int n, const uint16_t* adj, const int* perm) {
    uint64_t code = 0;
    int bit = 0;
    for (int i = 0; i < n; ++i) {
        uint16_t row = adj[perm[i]];
        for (int j = i + 1; j < n; ++j) {
            if ((row >> perm[j]) & 1U) code |= (1ULL << bit);
            ++bit;
        }
    }
    return code;
}

static inline void decode_graph(int n, uint64_t code, uint16_t* adj) {
    for (int i = 0; i < n; ++i) adj[i] = 0;
    int bit = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if ((code >> bit) & 1ULL) {
                adj[i] |= (uint16_t)(1U << j);
                adj[j] |= (uint16_t)(1U << i);
            }
            ++bit;
        }
    }
}

struct Partition {
    int order[MAXN];
    int cell_start[MAXN + 1];
    int ncells;
};

// 1-WL color refinement preserving cell order; completely deterministic & isomorphism-invariant
static void refine(int n, const uint16_t* adj, Partition& p) {
    int color[MAXN];
    while (p.ncells < n) {
        for (int c = 0; c < p.ncells; ++c)
            for (int idx = p.cell_start[c]; idx < p.cell_start[c + 1]; ++idx)
                color[p.order[idx]] = c;

        int new_order[MAXN];
        int new_starts[MAXN + 1];
        int new_nc = 0;
        int pos = 0;
        bool split = false;

        for (int c = 0; c < p.ncells; ++c) {
            int s = p.cell_start[c], e = p.cell_start[c + 1];
            if (e - s == 1) {
                new_starts[new_nc++] = pos;
                new_order[pos++] = p.order[s];
                continue;
            }
            // Compute signature for each vertex in cell: count of neighbors in each color cell (<= 10 cells, <= 4 bits each -> 40 bits fits in uint64_t!)
            uint64_t sig[MAXN];
            int idx_arr[MAXN];
            int len = e - s;
            for (int k = 0; k < len; ++k) {
                int v = p.order[s + k];
                uint16_t nb = adj[v];
                uint64_t h = 0;
                while (nb) {
                    int u = __builtin_ctz(nb);
                    nb &= nb - 1;
                    h += (1ULL << (4 * color[u]));
                }
                sig[k] = h;
                idx_arr[k] = k;
            }
            std::sort(idx_arr, idx_arr + len, [&](int a, int b) { return sig[a] < sig[b]; });
            for (int k = 0; k < len; ) {
                int k2 = k + 1;
                while (k2 < len && sig[idx_arr[k2]] == sig[idx_arr[k]]) ++k2;
                new_starts[new_nc++] = pos;
                for (int t = k; t < k2; ++t) new_order[pos++] = p.order[s + idx_arr[t]];
                k = k2;
            }
            if (sig[idx_arr[0]] != sig[idx_arr[len - 1]]) split = true;
        }
        new_starts[new_nc] = n;
        std::memcpy(p.order, new_order, n * sizeof(int));
        std::memcpy(p.cell_start, new_starts, (new_nc + 1) * sizeof(int));
        p.ncells = new_nc;
        if (!split) break;
    }
}

static void ir_search(int n, const uint16_t* adj, Partition p, uint64_t& best) {
    refine(n, adj, p);
    if (p.ncells == n) {
        uint64_t code = encode_graph(n, adj, p.order);
        if (code < best) best = code;
        return;
    }
    // Pick first non-singleton cell
    int target = -1;
    for (int c = 0; c < p.ncells; ++c) {
        if (p.cell_start[c + 1] - p.cell_start[c] > 1) { target = c; break; }
    }
    int s = p.cell_start[target], e = p.cell_start[target + 1];
    // Check if all vertices in target cell are pairwise twins (true or false)
    bool all_twins = true;
    int v0 = p.order[s];
    for (int i = s + 1; i < e; ++i) {
        int vi = p.order[i];
        if (((adj[v0] ^ adj[vi]) & ~((1U << v0) | (1U << vi))) != 0) {
            all_twins = false;
            break;
        }
    }
    int limit = all_twins ? (s + 1) : e;
    for (int pick = s; pick < limit; ++pick) {
        Partition child;
        child.ncells = p.ncells + 1;
        for (int c = 0; c <= target; ++c) child.cell_start[c] = p.cell_start[c];
        child.cell_start[target + 1] = s + 1;
        for (int c = target + 1; c <= p.ncells; ++c) child.cell_start[c + 1] = p.cell_start[c];
        for (int i = 0; i < s; ++i) child.order[i] = p.order[i];
        child.order[s] = p.order[pick];
        int pos = s + 1;
        for (int i = s; i < e; ++i) if (i != pick) child.order[pos++] = p.order[i];
        for (int i = e; i < n; ++i) child.order[i] = p.order[i];
        ir_search(n, adj, child, best);
    }
}

static uint64_t canonical_key(int n, const uint16_t* adj) {
    Partition p;
    for (int i = 0; i < n; ++i) p.order[i] = i;
    p.cell_start[0] = 0;
    p.cell_start[1] = n;
    p.ncells = 1;
    uint64_t best = ~0ULL;
    ir_search(n, adj, p, best);
    return best;
}

static bool is_connected(int n, const uint16_t* adj) {
    uint16_t mask = 1;
    while (true) {
        uint16_t nxt = mask;
        for (int i = 0; i < n; ++i) if ((mask >> i) & 1U) nxt |= adj[i];
        if (nxt == mask) return mask == (uint16_t)((1U << n) - 1U);
        mask = nxt;
    }
}

static bool is_bipartite(int n, const uint16_t* adj) {
    int col[MAXN];
    for (int i = 0; i < n; ++i) col[i] = -1;
    int q[MAXN], h = 0, t = 0;
    col[0] = 0; q[t++] = 0;
    while (h < t) {
        int u = q[h++];
        uint16_t nb = adj[u];
        while (nb) {
            int v = __builtin_ctz(nb);
            nb &= nb - 1;
            if (col[v] == -1) { col[v] = col[u] ^ 1; q[t++] = v; }
            else if (col[v] == col[u]) return false;
        }
    }
    return true;
}

// ============================================================================
// 3. Exact Integer Power Data, Charpoly Simple-Spectrum Test, Bareiss Solver
// ============================================================================
// Compute D[i][j] = (A^i)_{jj} for 0 <= i < n, and tr[k] = tr(A^k) for 0 <= k <= 2n-2
static void compute_powers(int n, const uint16_t* adj, int64_t D[MAXN][MAXN], int64_t tr[2 * MAXN]) {
    int64_t P[MAXN][MAXN], Q[MAXN][MAXN];
    int nbr[MAXN][MAXN], deg[MAXN];
    for (int i = 0; i < n; ++i) {
        deg[i] = 0;
        for (int j = 0; j < n; ++j) {
            P[i][j] = (i == j) ? 1 : 0;
            if ((adj[i] >> j) & 1U) nbr[i][deg[i]++] = j;
        }
    }
    for (int step = 0; step < n; ++step) {
        int64_t s = 0;
        for (int i = 0; i < n; ++i) {
            D[step][i] = P[i][i];
            s += P[i][i];
        }
        tr[step] = s;
        if (step == n - 1) break;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                int64_t sum = 0;
                for (int k = 0; k < deg[i]; ++k) sum += P[nbr[i][k]][j];
                Q[i][j] = sum;
            }
        std::memcpy(P, Q, sizeof(P));
    }
    // We now have P = A^{n-1}. Compute tr(A^n)..tr(A^{2n-2}) via A^{n-1} * A^k or continue multiply
    // Wait: tr(A^{2n-2}) <= 10 * 9^18 ~ 1.5e18 < 9.2e18 (fits in signed int64_t, or use __int128 to be 100% overflow-proof!)
    __int128 P128[MAXN][MAXN], Q128[MAXN][MAXN];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) P128[i][j] = P[i][j];
    for (int step = n; step <= 2 * n - 2; ++step) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                __int128 sum = 0;
                for (int k = 0; k < deg[i]; ++k) sum += P128[nbr[i][k]][j];
                Q128[i][j] = sum;
            }
        std::memcpy(P128, Q128, sizeof(P128));
        __int128 s = 0;
        for (int i = 0; i < n; ++i) s += P128[i][i];
        assert(s <= (int64_t)9000000000000000000LL);
        tr[step] = (int64_t)s;
    }
}

// Fast exact check if chi_A(x) is squarefree:
// Compute monic chi_A(x) = sum_{k=0}^n c[k] x^k from power sums tr[1..n] via Newton's identities.
// First check gcd(chi, chi') mod p (p = 1000000007 > n): if deg(gcd) == 0, PROVES simple spectrum over Z!
// Otherwise verify exact BigInt determinant of Hankel matrix G (or BigInt subresultant PRS).
static int64_t mod_pow(int64_t a, int64_t e, int64_t m) {
    int64_t r = 1;
    a %= m; if (a < 0) a += m;
    while (e) {
        if (e & 1) r = (r * a) % m;
        a = (a * a) % m;
        e >>= 1;
    }
    return r;
}

static bool poly_squarefree_modp(int n, const int64_t* c, int64_t p) {
    std::vector<int64_t> a(n + 1), b(n);
    for (int i = 0; i <= n; ++i) { a[i] = c[i] % p; if (a[i] < 0) a[i] += p; }
    for (int i = 0; i < n; ++i) { b[i] = ((__int128)(i + 1) * a[i + 1]) % p; }
    auto trim = [](std::vector<int64_t>& v) { while (!v.empty() && v.back() == 0) v.pop_back(); };
    trim(a); trim(b);
    while (!b.empty()) {
        int da = (int)a.size() - 1, db = (int)b.size() - 1;
        if (da < db) { std::swap(a, b); continue; }
        int64_t inv = mod_pow(b.back(), p - 2, p);
        while ((int)a.size() - 1 >= db && !a.empty()) {
            int shift = (int)a.size() - 1 - db;
            int64_t fac = (a.back() * inv) % p;
            for (int i = 0; i <= db; ++i) {
                a[shift + i] -= (fac * b[i]) % p;
                if (a[shift + i] < 0) a[shift + i] += p;
            }
            trim(a);
        }
        std::swap(a, b);
    }
    return a.size() == 1;
}

// Exact BigInt Bareiss rank/solver on m x (m + rhs) matrix M (first m cols square left block).
// If full rank: returns true, sets den > 0, and X (m x rhs) with M_left * X = den * M_right.
static bool bareiss_solve(int m, int rhs, std::vector<std::vector<BigInt>>& A,
                          BigInt& den, std::vector<std::vector<BigInt>>& X) {
    int K = m + rhs;
    BigInt prev(1);
    for (int k = 0; k < m; ++k) {
        int piv = -1;
        for (int i = k; i < m; ++i) {
            if (!A[i][k].is_zero()) { piv = i; break; }
        }
        if (piv == -1) return false;
        if (piv != k) std::swap(A[k], A[piv]);
        BigInt akk = A[k][k];
        for (int i = k + 1; i < m; ++i) {
            for (int j = k + 1; j < K; ++j) {
                BigInt num = akk * A[i][j] - A[i][k] * A[k][j];
                A[i][j] = (k == 0) ? num : BigInt::divexact(num, prev);
            }
            A[i][k] = BigInt(0);
        }
        prev = akk;
    }
    den = A[m - 1][m - 1];
    assert(!den.is_zero());
    X.assign(m, std::vector<BigInt>(rhs));
    for (int c = 0; c < rhs; ++c) {
        for (int i = m - 1; i >= 0; --i) {
            BigInt num = den * A[i][m + c];
            for (int j = i + 1; j < m; ++j) num = num - A[i][j] * X[j][c];
            X[i][c] = BigInt::divexact(num, A[i][i]);
        }
    }
    if (den.sign < 0) {
        den.negate();
        for (int i = 0; i < m; ++i)
            for (int c = 0; c < rhs; ++c) X[i][c].negate();
    }
    return true;
}

static bool has_simple_spectrum_exact(int n, const int64_t tr[2 * MAXN]) {
    // Compute charpoly c[0..n] via Newton's identities (exact in __int128 -> int64_t)
    int64_t c[MAXN + 1];
    c[n] = 1;
    for (int k = 1; k <= n; ++k) {
        __int128 s = 0;
        for (int j = 1; j <= k; ++j) s += (__int128)tr[j] * c[n - k + j];
        assert(s % k == 0);
        c[n - k] = (int64_t)(-s / k);
    }
    // Fast exact certificate: if squarefree mod 1000000007 (or mod 1000000009), MUST be squarefree over Z!
    if (poly_squarefree_modp(n, c, 1000000007LL)) return true;
    if (poly_squarefree_modp(n, c, 1000000009LL)) return true;
    // Exact fallback: check det(G) != 0 via BigInt Bareiss!
    std::vector<std::vector<BigInt>> G(n, std::vector<BigInt>(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) G[i][j] = BigInt(tr[i + j]);
    BigInt den;
    std::vector<std::vector<BigInt>> dummy;
    return bareiss_solve(n, 0, G, den, dummy);
}

// Compute exact integer null vector w != 0 of D (n x n, row 1 is 0) with D * w = 0
static void compute_null_w(int n, const int64_t D[MAXN][MAXN], std::vector<BigInt>& w) {
    // Build (n-1) x n matrix from rows 0, 2, 3, ..., n-1 of D
    int nrows = n - 1;
    std::vector<std::vector<BigInt>> A(nrows, std::vector<BigInt>(n));
    for (int i = 0; i < nrows; ++i) {
        int r = (i == 0) ? 0 : (i + 1);
        for (int j = 0; j < n; ++j) A[i][j] = BigInt(D[r][j]);
    }
    // Fraction-free Bareiss with column pivoting to find rank r <= n-1 and a free column
    std::vector<int> piv_col;
    std::vector<int> col_perm(n);
    for (int j = 0; j < n; ++j) col_perm[j] = j;
    BigInt prev(1);
    int r = 0;
    for (int k = 0; k < nrows; ++k) {
        int pr = -1, pc = -1;
        for (int c = k; c < n && pr == -1; ++c)
            for (int i = k; i < nrows; ++i)
                if (!A[i][c].is_zero()) { pr = i; pc = c; break; }
        if (pr == -1) break;
        if (pr != k) std::swap(A[k], A[pr]);
        if (pc != k) {
            std::swap(col_perm[k], col_perm[pc]);
            for (int i = 0; i < nrows; ++i) std::swap(A[i][k], A[i][pc]);
        }
        BigInt akk = A[k][k];
        for (int i = k + 1; i < nrows; ++i) {
            for (int j = k + 1; j < n; ++j) {
                BigInt num = akk * A[i][j] - A[i][k] * A[k][j];
                A[i][j] = (k == 0) ? num : BigInt::divexact(num, prev);
            }
            A[i][k] = BigInt(0);
        }
        prev = akk;
        r = k + 1;
    }
    assert(r < n);
    // Free variable at column r (in permuted order): set x[r] = A[r-1][r-1] (the determinant), solve x[0..r-1]
    BigInt det = (r > 0) ? A[r - 1][r - 1] : BigInt(1);
    std::vector<BigInt> xp(n, BigInt(0));
    xp[r] = det;
    for (int i = r - 1; i >= 0; --i) {
        BigInt num = -A[i][r] * xp[r];
        for (int j = i + 1; j < r; ++j) num = num - A[i][j] * xp[j];
        xp[i] = BigInt::divexact(num, A[i][i]);
    }
    // Divide by global gcd to keep w minimal!
    BigInt g(0);
    for (int i = 0; i < n; ++i) g = BigInt::gcd(g, xp[i]);
    assert(!g.is_zero());
    w.assign(n, BigInt(0));
    for (int i = 0; i < n; ++i) w[col_perm[i]] = BigInt::divexact(xp[i], g);
    // Assert D * w == 0!
    for (int row = 0; row < n; ++row) {
        BigInt s(0);
        for (int j = 0; j < n; ++j) s = s + BigInt(D[row][j]) * w[j];
        assert(s.is_zero());
    }
}

// ============================================================================
// 4. Numerical Procrustes Search (proposes candidate T ONLY; never certifies!)
// ============================================================================
static void jacobi_sym(int n, const double* Ain, double* d, double* V) {
    double A[MAXN * MAXN];
    std::memcpy(A, Ain, n * n * sizeof(double));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) V[i * n + j] = (i == j) ? 1.0 : 0.0;
    for (int sweep = 0; sweep < 50; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) off += std::abs(A[p * n + q]);
        if (off < 1e-14) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::abs(apq) < 1e-16) continue;
                double app = A[p * n + p], aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c, h = t * apq;
                A[p * n + p] = app - h; A[q * n + q] = aqq + h;
                A[p * n + q] = A[q * n + p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double arp = A[r * n + p], arq = A[r * n + q];
                    A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                    A[r * n + q] = A[q * n + r] = s * arp + c * arq;
                }
                for (int r = 0; r < n; ++r) {
                    double vrp = V[r * n + p], vrq = V[r * n + q];
                    V[r * n + p] = c * vrp - s * vrq;
                    V[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    int perm[MAXN];
    for (int i = 0; i < n; ++i) { d[i] = A[i * n + i]; perm[i] = i; }
    std::sort(perm, perm + n, [&](int a, int b) { return d[a] < d[b]; });
    double d2[MAXN], V2[MAXN * MAXN];
    for (int j = 0; j < n; ++j) {
        d2[j] = d[perm[j]];
        for (int i = 0; i < n; ++i) V2[i * n + j] = V[i * n + perm[j]];
    }
    std::memcpy(d, d2, n * sizeof(double));
    std::memcpy(V, V2, n * n * sizeof(double));
}

static void polar_orth(int m, const double* X, double* Q) {
    double C[MAXN * MAXN];
    for (int i = 0; i < m; ++i)
        for (int j = i; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k < m; ++k) s += X[k * m + i] * X[k * m + j];
            C[i * m + j] = C[j * m + i] = s;
        }
    double evals[MAXN], V[MAXN * MAXN], U[MAXN * MAXN];
    jacobi_sym(m, C, evals, V);
    bool valid_col[MAXN];
    for (int j = 0; j < m; ++j) {
        if (evals[j] > 1e-20) {
            double invs = 1.0 / std::sqrt(evals[j]);
            for (int i = 0; i < m; ++i) {
                double s = 0.0;
                for (int k = 0; k < m; ++k) s += X[i * m + k] * V[k * m + j];
                U[i * m + j] = s * invs;
            }
            valid_col[j] = true;
        } else {
            for (int i = 0; i < m; ++i) U[i * m + j] = 0.0;
            valid_col[j] = false;
        }
    }
    // Gram-Schmidt complete any zero singular columns of U to a full orthonormal basis!
    for (int j = 0; j < m; ++j) {
        if (valid_col[j]) continue;
        for (int basis = 0; basis < m; ++basis) {
            double vec[MAXN];
            for (int i = 0; i < m; ++i) vec[i] = (i == basis) ? 1.0 : 0.0;
            for (int k = 0; k < m; ++k) {
                if (!valid_col[k]) continue;
                double dot = 0.0;
                for (int i = 0; i < m; ++i) dot += vec[i] * U[i * m + k];
                for (int i = 0; i < m; ++i) vec[i] -= dot * U[i * m + k];
            }
            double nrm2 = 0.0;
            for (int i = 0; i < m; ++i) nrm2 += vec[i] * vec[i];
            if (nrm2 > 1e-12) {
                double inv = 1.0 / std::sqrt(nrm2);
                for (int i = 0; i < m; ++i) U[i * m + j] = vec[i] * inv;
                valid_col[j] = true;
                break;
            }
        }
    }
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k < m; ++k) s += U[i * m + k] * V[j * m + k];
            Q[i * m + j] = s;
        }
}

static void rand_orth(int m, std::mt19937_64& rng, double* Q) {
    std::normal_distribution<double> nd(0.0, 1.0);
    for (int i = 0; i < m * m; ++i) Q[i] = nd(rng);
    for (int j = 0; j < m; ++j) {
        for (int k = 0; k < j; ++k) {
            double dot = 0.0;
            for (int i = 0; i < m; ++i) dot += Q[i * m + j] * Q[i * m + k];
            for (int i = 0; i < m; ++i) Q[i * m + j] -= dot * Q[i * m + k];
        }
        double nrm = 0.0;
        for (int i = 0; i < m; ++i) nrm += Q[i * m + j] * Q[i * m + j];
        double inv = 1.0 / std::sqrt(std::max(nrm, 1e-30));
        for (int i = 0; i < m; ++i) Q[i * m + j] *= inv;
    }
}

// Fast exact verification of candidate integer T (n x (n-1)) against exact (C, w):
// Let j = argmax |w_i|, orient w_j > 0.
// Check U_j = -sum_{i != j} w_i T_i >= 0, and solve T_{-j} * Vtilde = det * C_{-j} with Vtilde >= 0!
static bool certify_T_exact(int n, const std::vector<std::vector<BigInt>>& C,
                            std::vector<BigInt> w, const int64_t T[MAXN][MAXN]) {
    int m = n - 1;
    // Choose j with maximal |w_j|
    int jmax = 0;
    for (int i = 1; i < n; ++i)
        if (BigInt::cmp_abs(w[i], w[jmax]) > 0) jmax = i;
    assert(w[jmax].sign != 0);
    if (w[jmax].sign < 0) {
        for (int i = 0; i < n; ++i) w[i].negate();
    }
    // Check T >= 0 and U_j = -sum_{i != jmax} w_i T_i >= 0
    for (int i = 0; i < n; ++i)
        for (int b = 0; b < m; ++b)
            if (T[i][b] < 0) return false;
    for (int b = 0; b < m; ++b) {
        BigInt uj(0);
        for (int i = 0; i < n; ++i) {
            if (i == jmax) continue;
            uj = uj - w[i] * BigInt(T[i][b]);
        }
        if (uj.sign < 0) return false;
    }
    // Solve T_{-jmax} * Vtilde = dT * C_{-jmax} via exact Bareiss on the TINY (n-1) x (n-1) matrix T_{-jmax}!
    std::vector<std::vector<BigInt>> A(m, std::vector<BigInt>(m + n));
    int r = 0;
    for (int i = 0; i < n; ++i) {
        if (i == jmax) continue;
        for (int b = 0; b < m; ++b) A[r][b] = BigInt(T[i][b]);
        for (int c = 0; c < n; ++c) A[r][m + c] = C[i][c];
        ++r;
    }
    BigInt dT;
    std::vector<std::vector<BigInt>> Vt;
    if (!bareiss_solve(m, n, A, dT, Vt)) return false;
    for (int b = 0; b < m; ++b)
        for (int c = 0; c < n; ++c)
            if (Vt[b][c].sign < 0) return false;
    return true;
}

// Exact classification of a single connected graph G on n vertices:
// 0 = repeated spectrum
// 1 = bipartite (simple spectrum; Theorem 1 => cp-rank <= ceil(n/2) <= n-1)
// 2 = equal columns of D (simple spectrum, non-bipartite => rank_+ <= n-1)
// 3 = inscribed cone (max_i M_ii <= (n-1)/(n(n-2)); Theorem 2 => cp-rank <= n-1)
// 4 = two-center / double-star (exact integer check)
// 5 = rational basis (exact integer Bareiss certificate U V = C)
// 6 = FAILED (unresolved / potential witness!)
static int audit_one_graph(int n, uint64_t code, bool* out_low_rank = nullptr, int64_t out_T[MAXN][MAXN] = nullptr) {
    if (out_low_rank) *out_low_rank = false;
    uint16_t adj[MAXN];
    decode_graph(n, code, adj);
    int64_t D[MAXN][MAXN], tr[2 * MAXN];
    compute_powers(n, adj, D, tr);

    if (!has_simple_spectrum_exact(n, tr)) return 0;
    if (is_bipartite(n, adj)) return 1;

    // Check equal columns of D (exact int64_t)
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            bool eq = true;
            for (int r = 0; r < n; ++r) if (D[r][i] != D[r][j]) { eq = false; break; }
            if (eq) return 2;
        }
    }

    // Exact integer null vector w of D
    std::vector<BigInt> w;
    compute_null_w(n, D, w);

    // Quick exact double-star shortcut: if |P| <= 1 or |N| <= 1, double-star ALWAYS holds!
    int nP = 0, nN = 0;
    for (int i = 0; i < n; ++i) {
        if (w[i].sign > 0) ++nP;
        else if (w[i].sign < 0) ++nN;
    }
    if (nP <= 1 || nN <= 1) return 4;

    // Exact mixing matrix M = C / den via Bareiss on [G | D]
    std::vector<std::vector<BigInt>> GD(n, std::vector<BigInt>(2 * n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            GD[i][j] = BigInt(tr[i + j]);
            GD[i][n + j] = BigInt(D[i][j]);
        }
    }
    BigInt den;
    std::vector<std::vector<BigInt>> X;
    bool ok = bareiss_solve(n, n, GD, den, X);
    assert(ok);

    std::vector<std::vector<BigInt>> C(n, std::vector<BigInt>(n));
    for (int i = 0; i < n; ++i) {
        BigInt row_sum(0), w_dot(0);
        for (int j = 0; j < n; ++j) {
            BigInt s(0);
            for (int b = 0; b < n; ++b) s = s + BigInt(D[b][i]) * X[b][j];
            assert(s.sign > 0);
            C[i][j] = s;
            row_sum = row_sum + s;
            w_dot = w_dot + s * w[j];
        }
        assert(row_sum == den);
        assert(w_dot.is_zero());
    }

    // Theorem 2 (Exact integer Inscribed-Cone check): n*(n-2)*C[i][i] <= (n-1)*den for all i
    BigInt rhs_cone = BigInt((int64_t)(n - 1)) * den;
    BigInt lhs_fac((int64_t)(n * (n - 2)));
    bool cone_ok = true;
    for (int i = 0; i < n; ++i) {
        if ((lhs_fac * C[i][i]) > rhs_cone) { cone_ok = false; break; }
    }
    if (cone_ok) return 3;

    // Exact integer Double-Star check
    std::vector<int> P, N;
    for (int i = 0; i < n; ++i) {
        if (w[i].sign > 0) P.push_back(i);
        else if (w[i].sign < 0) N.push_back(i);
    }
    std::vector<BigInt> dvec(n);
    for (int r = 0; r < n; ++r) {
        BigInt s(0);
        for (int k : P) s = s + C[r][k] * w[k];
        dvec[r] = s;
    }
    for (int pi : P) {
        for (int nj : N) {
            bool ds = true;
            for (int r = 0; r < n; ++r) {
                if ((C[r][pi] * w[pi] - C[r][nj] * w[nj]) < dvec[r]) { ds = false; break; }
            }
            if (ds) return 4;
        }
    }

    // Numerical Procrustes search to propose integer T, then EXACT BigInt certification!
    double A_dbl[MAXN * MAXN];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) A_dbl[i * n + j] = ((adj[i] >> j) & 1U) ? 1.0 : 0.0;
    double ev[MAXN], eV[MAXN * MAXN];
    jacobi_sym(n, A_dbl, ev, eV);
    double M_dbl[MAXN * MAXN];
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) {
                double a = eV[i * n + k], b = eV[j * n + k];
                s += (a * a) * (b * b);
            }
            M_dbl[i * n + j] = M_dbl[j * n + i] = s;
        }
    double md[MAXN], mV[MAXN * MAXN];
    jacobi_sym(n, M_dbl, md, mV);
    int m = n - 1;
    double S[MAXN * MAXN];
    double sgn = (mV[0 * n + (n - 1)] < 0.0) ? -1.0 : 1.0;
    for (int j = 0; j < m; ++j) {
        double sc = std::sqrt(std::max(0.0, md[j + 1]));
        if (j == m - 1) sc *= sgn;
        for (int i = 0; i < n; ++i) S[i * m + j] = mV[i * n + (j + 1)] * sc;
    }

    // Build initial Householder Q0
    double Q0[MAXN * MAXN], Q[MAXN * MAXN], R[MAXN * MAXN], Xm[MAXN * MAXN];
    double Z[MAXN], inv_sm = 1.0 / std::sqrt((double)m);
    for (int i = 0; i < m; ++i) Z[i] = inv_sm;
    Z[m - 1] -= 1.0;
    double z2 = 0.0;
    for (int i = 0; i < m; ++i) z2 += Z[i] * Z[i];
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            Q0[i * m + j] = (i == j ? 1.0 : 0.0) - 2.0 * Z[i] * Z[j] / z2;

    // Also compute missing nullspace of [S | w] if md[1] < 1e-10 (rank(M) <= n-2)
    bool low_rank = (md[1] < 1e-10);
    if (out_low_rank) *out_low_rank = low_rank;
    double extra_null[MAXN * MAXN];
    int n_extra = 0;
    if (low_rank) {
        // The columns of mV with md[k] < 1e-10 are null vectors of M; we need ones orthogonal to w!
        // Compute double w normalized
        double wd[MAXN];
        // Approximate w direction from its top limbs
        int max_limbs = 0;
        for (int i = 0; i < n; ++i) max_limbs = std::max(max_limbs, (int)w[i].d.size());
        double wnrm = 0.0;
        for (int i = 0; i < n; ++i) {
            double val = 0.0;
            if (!w[i].is_zero()) {
                int sz = (int)w[i].d.size();
                if (sz == max_limbs) {
                    val = (double)w[i].d[sz - 1];
                    if (sz >= 2) val += (double)w[i].d[sz - 2] / 4294967296.0;
                } else if (sz == max_limbs - 1) {
                    val = (double)w[i].d[sz - 1] / 4294967296.0;
                }
                val *= w[i].sign;
            }
            wd[i] = val;
            wnrm += val * val;
        }
        wnrm = std::sqrt(std::max(wnrm, 1e-30));
        for (int i = 0; i < n; ++i) wd[i] /= wnrm;
        for (int k = 0; k < n && md[k] < 1e-10; ++k) {
            double vec[MAXN];
            double dot = 0.0;
            for (int i = 0; i < n; ++i) { vec[i] = mV[i * n + k]; dot += vec[i] * wd[i]; }
            for (int i = 0; i < n; ++i) vec[i] -= dot * wd[i];
            // Orthogonalize against previous extra_null
            for (int e = 0; e < n_extra; ++e) {
                double d2 = 0.0;
                for (int i = 0; i < n; ++i) d2 += vec[i] * extra_null[i * MAXN + e];
                for (int i = 0; i < n; ++i) vec[i] -= d2 * extra_null[i * MAXN + e];
            }
            double vn = 0.0;
            for (int i = 0; i < n; ++i) vn += vec[i] * vec[i];
            if (vn > 1e-8) {
                double inv = 1.0 / std::sqrt(vn);
                for (int i = 0; i < n; ++i) extra_null[i * MAXN + n_extra] = vec[i] * inv;
                ++n_extra;
            }
        }
    }

    std::mt19937_64 rng(code ^ 0x9E3779B97F4A7C15ULL);
    int64_t T[MAXN][MAXN];
    for (int jtry = 0; jtry < 40; ++jtry) {
        if (jtry == 0) std::memcpy(Q, Q0, m * m * sizeof(double));
        else {
            double U[MAXN * MAXN];
            rand_orth(m - 1, rng, U);
            for (int i = 0; i < m - 1; ++i)
                for (int j = 0; j < m; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < m - 1; ++k) s += U[i * (m - 1) + k] * Q0[k * m + j];
                    Q[i * m + j] = s;
                }
            for (int j = 0; j < m; ++j) Q[(m - 1) * m + j] = Q0[(m - 1) * m + j];
        }
        int niter = (jtry < 8) ? 140 : 320;
        double best_tried = 0.0;
        for (int k = 0; k < niter; ++k) {
            double mn = 1e9;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < m; ++j) {
                    double s = 0.0;
                    for (int c = 0; c < m; ++c) s += S[i * m + c] * Q[c * m + j];
                    R[i * m + j] = s;
                    if (s < mn) mn = s;
                }
            if (mn > 1e-7 && (best_tried == 0.0 || mn > best_tried * 1.25 || k == niter - 1)) {
                best_tried = std::max(best_tried, mn);
                double Ruse[MAXN * MAXN];
                std::memcpy(Ruse, R, n * m * sizeof(double));
                if (low_rank && n_extra > 0) {
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j < m; ++j) {
                            double add = 0.0;
                            for (int e = 0; e < n_extra; ++e) add += extra_null[i * MAXN + e] * Q[e * m + j];
                            Ruse[i * m + j] += mn * 0.08 * add;
                        }
                }
                double scales[3] = {1e5, 1e9, 1e13};
                for (int si = 0; si < 3; ++si) {
                    double sc = scales[si];
                    if (sc * mn < 20.0 && si < 2) continue;
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j < m; ++j)
                            T[i][j] = (int64_t)std::llround(Ruse[i * m + j] * sc);
                    if (certify_T_exact(n, C, w, T)) {
                        if (out_T) {
                            for (int i = 0; i < n; ++i)
                                for (int j = 0; j < m; ++j) out_T[i][j] = T[i][j];
                        }
                        return 5;
                    }
                }
            }
            double fl = 0.024 / (1.0 + 0.03 * k);
            for (int a = 0; a < m; ++a)
                for (int b = 0; b < m; ++b) {
                    double s = 0.0;
                    for (int i = 0; i < n; ++i) {
                        double rv = R[i * m + b];
                        s += S[i * m + a] * (rv > fl ? rv : fl);
                    }
                    Xm[a * m + b] = s;
                }
            polar_orth(m, Xm, Q);
        }
    }
    return 6;
}

// ============================================================================
// 5. Parallel Layer-by-Layer Exhaustive Generation & Audit
// ============================================================================
int main(int argc, char** argv) {
    int nmax = (argc > 1) ? std::atoi(argv[1]) : 9;
    int nthreads = (argc > 2) ? std::atoi(argv[2]) : 48;
    const char* sample_path = (argc > 3) ? argv[3] : nullptr;
    omp_set_num_threads(nthreads);
    auto t0 = std::chrono::steady_clock::now();

    printf("PC-90548 Exact Integer Auditor (nmax=%d, threads=%d)\n", nmax, nthreads);
    fflush(stdout);

    // Start with n=1: single graph with code 0
    std::vector<uint64_t> layer = {0ULL};
    for (int n = 2; n <= nmax; ++n) {
        auto tn0 = std::chrono::steady_clock::now();
        // Extend all graphs in `layer` (size n-1) to size n by adding a minimum-degree vertex!
        int prev_n = n - 1;
        // Partition generated canonical codes into 256 buckets by hash to dedup fast in parallel!
        constexpr int NB = 256;
        std::vector<std::vector<uint64_t>> buckets(NB);
        #pragma omp parallel
        {
            std::vector<std::vector<uint64_t>> local_b(NB);
            uint16_t adj[MAXN];
            int deg[MAXN];
            #pragma omp for schedule(dynamic, 64)
            for (size_t idx = 0; idx < layer.size(); ++idx) {
                decode_graph(prev_n, layer[idx], adj);
                for (int i = 0; i < prev_n; ++i) deg[i] = __builtin_popcount((unsigned)adj[i]);
                uint32_t max_mask = 1U << prev_n;
                for (uint32_t row = 0; row < max_mask; ++row) {
                    int d = __builtin_popcount(row);
                    bool min_ok = true;
                    for (int i = 0; i < prev_n; ++i) {
                        if (deg[i] + (int)((row >> i) & 1U) < d) { min_ok = false; break; }
                    }
                    if (!min_ok) continue;
                    uint16_t hadj[MAXN];
                    for (int i = 0; i < prev_n; ++i)
                        hadj[i] = adj[i] | (uint16_t)(((row >> i) & 1U) << prev_n);
                    hadj[prev_n] = (uint16_t)row;
                    uint64_t key = canonical_key(n, hadj);
                    uint32_t b = (uint32_t)((key * 11400714819323198485ULL) >> 56);
                    local_b[b].push_back(key);
                }
            }
            #pragma omp critical
            {
                for (int b = 0; b < NB; ++b) {
                    buckets[b].insert(buckets[b].end(), local_b[b].begin(), local_b[b].end());
                }
            }
        }
        // Parallel sort & unique per bucket
        #pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < NB; ++b) {
            auto& vec = buckets[b];
            std::sort(vec.begin(), vec.end());
            vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
        }
        std::vector<uint64_t> next_layer;
        size_t tot_unlab = 0;
        for (int b = 0; b < NB; ++b) tot_unlab += buckets[b].size();
        next_layer.reserve(tot_unlab);
        for (int b = 0; b < NB; ++b) {
            next_layer.insert(next_layer.end(), buckets[b].begin(), buckets[b].end());
            std::vector<uint64_t>().swap(buckets[b]);
        }
        layer.swap(next_layer);

        // Filter connected graphs at order n
        std::vector<uint64_t> conn;
        conn.reserve(layer.size());
        for (uint64_t code : layer) {
            uint16_t adj[MAXN];
            decode_graph(n, code, adj);
            if (is_connected(n, adj)) conn.push_back(code);
        }
        auto tn1 = std::chrono::steady_clock::now();
        double gen_sec = std::chrono::duration<double>(tn1 - tn0).count();
        printf("Order n=%2d: total_unlabeled=%zu  connected=%zu  (gen=%.2fs)\n",
               n, layer.size(), conn.size(), gen_sec);
        fflush(stdout);

        if (n < 3) continue;

        // Audit all connected graphs at order n in parallel!
        std::atomic<uint64_t> counts[7] = {};
        std::atomic<uint64_t> done_cnt{0};
        uint64_t total_conn = conn.size();
        struct SampleRec {
            int cat;
            int low_rank;
            uint64_t code;
            int64_t T[MAXN][MAXN];
        };
        std::vector<SampleRec> samples;
        int sample_quota[7] = {50, 50, 50, 50, 50, 50, 0};
        int low_rank_quota = 50;
        bool want_samples = (sample_path != nullptr && n == nmax);

        #pragma omp parallel
        {
            uint64_t lc[7] = {};
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < total_conn; ++i) {
                bool lr = false;
                int64_t Tbuf[MAXN][MAXN] = {};
                int res = audit_one_graph(n, conn[i], want_samples ? &lr : nullptr, want_samples ? Tbuf : nullptr);
                lc[res]++;
                if (want_samples && res < 6) {
                    bool take = false;
                    #pragma omp critical(sample_lock)
                    {
                        if (res == 5 && lr && low_rank_quota > 0) {
                            --low_rank_quota;
                            take = true;
                        } else if (sample_quota[res] > 0) {
                            --sample_quota[res];
                            take = true;
                        }
                        if (take) {
                            SampleRec rec;
                            rec.cat = res;
                            rec.low_rank = lr ? 1 : 0;
                            rec.code = conn[i];
                            std::memcpy(rec.T, Tbuf, sizeof(Tbuf));
                            samples.push_back(rec);
                        }
                    }
                }
                if (res == 6) {
                    #pragma omp critical
                    {
                        uint16_t adj[MAXN];
                        decode_graph(n, conn[i], adj);
                        printf("UNRESOLVED n=%d code=%llu adj=[", n, (unsigned long long)conn[i]);
                        for (int v = 0; v < n; ++v) printf("%u%s", adj[v], v + 1 < n ? "," : "");
                        printf("]\n");
                        fflush(stdout);
                    }
                }
                uint64_t d = ++done_cnt;
                if (total_conn >= 500000 && d % 500000 == 0) {
                    #pragma omp critical
                    {
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - tn1).count();
                        printf("  [n=%d progress] %llu / %llu (%.1f%%) elapsed=%.1fs unresolved=%llu\n",
                               n, (unsigned long long)d, (unsigned long long)total_conn,
                               100.0 * d / total_conn, el, (unsigned long long)counts[6].load());
                        fflush(stdout);
                    }
                }
            }
            for (int k = 0; k < 7; ++k) counts[k] += lc[k];
        }
        if (want_samples) {
            std::sort(samples.begin(), samples.end(), [](const SampleRec& a, const SampleRec& b) {
                if (a.cat != b.cat) return a.cat < b.cat;
                if (a.low_rank != b.low_rank) return a.low_rank > b.low_rank;
                return a.code < b.code;
            });
            FILE* fp = std::fopen(sample_path, "w");
            assert(fp != nullptr);
            fprintf(fp, "# n=%d stratified cross-check sample (cat: 0=repeated 1=bipartite 2=equal 3=cone 4=star 5=rational)\n", n);
            for (const auto& rec : samples) {
                uint16_t adj[MAXN];
                decode_graph(n, rec.code, adj);
                fprintf(fp, "%d %d %llu [", rec.cat, rec.low_rank, (unsigned long long)rec.code);
                for (int v = 0; v < n; ++v) fprintf(fp, "%u%s", adj[v], v + 1 < n ? "," : "");
                fprintf(fp, "]");
                if (rec.cat == 5) {
                    fprintf(fp, " [");
                    for (int i = 0; i < n; ++i) {
                        fprintf(fp, "[");
                        for (int j = 0; j < n - 1; ++j)
                            fprintf(fp, "%lld%s", (long long)rec.T[i][j], j + 1 < n - 1 ? "," : "");
                        fprintf(fp, "]%s", i + 1 < n ? "," : "");
                    }
                    fprintf(fp, "]");
                }
                fprintf(fp, "\n");
            }
            std::fclose(fp);
            printf("Wrote %zu stratified n=%d cross-check samples to %s\n", samples.size(), n, sample_path);
            fflush(stdout);
        }
        double aud_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tn1).count();
        printf("RESULT n=%2d: repeated=%llu bipartite=%llu equal=%llu cone=%llu star=%llu rational=%llu FAILED=%llu (audit=%.2fs)\n",
               n,
               (unsigned long long)counts[0].load(),
               (unsigned long long)counts[1].load(),
               (unsigned long long)counts[2].load(),
               (unsigned long long)counts[3].load(),
               (unsigned long long)counts[4].load(),
               (unsigned long long)counts[5].load(),
               (unsigned long long)counts[6].load(),
               aud_sec);
        fflush(stdout);
        if (counts[6].load() > 0) {
            printf("STOPPING: %llu unresolved graphs found at n=%d!\n", (unsigned long long)counts[6].load(), n);
            return 2;
        }
    }
    double tot_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("ALL ORDERS 3..%d CERTIFIED WITH 0 UNRESOLVED IN %.2fs!\n", nmax, tot_sec);
    return 0;
}
