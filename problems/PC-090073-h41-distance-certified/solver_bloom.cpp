// Independent engine 1 (Bloom-accelerated, m1(x), descending high-pivot lifts).
// Build: g++ -std=c++20 -O3 -march=native -pthread solver_bloom.cpp -o solver_bloom
// Keep assertions enabled.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using W = uint64_t;
using U = __uint128_t;
using Word = array<W, 8>;

constexpr W MASK41 = (1ULL << 41) - 1;
constexpr W rot41(W x, int t) { return ((x << t) | (x >> (41 - t))) & MASK41; }
constexpr W mul41(W a, W b) {
    W v = 0;
    for (; a; a &= a - 1) v ^= rot41(b, countr_zero(a));
    return v;
}
inline int msb128(U x) {
    return (x >> 64) ? 127 - countl_zero(W(x >> 64)) : 63 - countl_zero(W(x));
}
inline int wt128(U x) { return popcount(W(x)) + popcount(W(x >> 64)); }

// Factor m1(x) = x^20 + x^19 + x^17 + x^16 + x^14 + x^11 + x^10 + x^9 + x^6 + x^4 + x^3 + x + 1
constexpr unsigned M1 = (1u<<20)|(1u<<19)|(1u<<17)|(1u<<16)|(1u<<14)|
                        (1u<<11)|(1u<<10)|(1u<<9)|(1u<<6)|(1u<<4)|(1u<<3)|(1u<<1)|1u;

unsigned rem_m1(W x) {
    for (int i = 41; i >= 20; --i)
        if ((x >> i) & 1) x ^= W(M1) << (i - 20);
    return unsigned(x);
}

U col[328];
W blocks[8][3];
W sig[328];
unsigned char orient[1 << 20];
unsigned part[3][1 << 14];

struct Eq { U s = 0, w = 0; };
Eq piv[123];
Eq lift[328];
vector<U> kernel_basis;
int ff = -1, gg = -1;
int threshold = 24;
int collect_exact = 0;

void init_tables() {
    ifstream in("columns.txt");
    assert(in);
    for (int j = 0; j < 8; ++j) {
        for (int k = 0; k < 3; ++k) {
            W &s = blocks[j][k];
            assert(in >> s);
            assert(s <= MASK41);
            for (int i = 0; i < 41; ++i)
                col[41 * j + i] |= U(rot41(s, i)) << (41 * k);
        }
    }
    assert(rem_m1((W(1) << 41) | 1) == 0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < (1 << 14); ++j)
            part[i][j] = rem_m1(W(j) << (14 * i));
    for (unsigned i = 1; i < (1u << 20); ++i) {
        if (orient[i]) continue;
        unsigned c = i;
        for (int j = 41; j > 0; --j) {
            assert(!orient[c]);
            orient[c] = static_cast<unsigned char>(j);
            c = (c << 1) ^ ((c >> 19) ? M1 : 0);
        }
        assert(c == i);
    }
}

inline unsigned fast_rem(W x) {
    return part[0][x & 16383] ^ part[1][(x >> 14) & 16383] ^ part[2][x >> 28];
}

inline W canon_det(W x) {
    int j = orient[fast_rem(x)];
    if (j) return rot41(x, j);
    W best = x;
    for (int i = 1; i < 41; ++i) best = min(best, rot41(x, i));
    return best;
}

void prepare_pair(int f, int g) {
    ff = f;
    gg = g;
    W h[3]{};
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        h[i] = mul41(blocks[f][j], blocks[g][k]) ^ mul41(blocks[f][k], blocks[g][j]);
    }
    for (int i = 0; i < 8; ++i) {
        W s = 0;
        for (int k = 0; k < 3; ++k) s ^= mul41(h[k], blocks[i][k]);
        assert((i != f && i != g) || !s);
        for (int j = 0; j < 41; ++j) {
            sig[i * 41 + j] = rot41(s, j);
            assert(canon_det(s) == canon_det(sig[i * 41 + j]));
        }
    }
    kernel_basis.clear();
    fill(piv, piv + 123, Eq{});
    for (int i = 0; i < 82; ++i) {
        U s = col[i < 41 ? f * 41 + i : g * 41 + i - 41];
        U w = U(1) << i;
        while (s) {
            int k = msb128(s);
            if (!piv[k].s) { piv[k] = {s, w}; break; }
            s ^= piv[k].s;
            w ^= piv[k].w;
        }
        if (!s) kernel_basis.push_back(w);
    }
    assert(kernel_basis.size() <= 3);
    for (int i = 0; i < 328; ++i) {
        Eq e{col[i], 0};
        for (int j = 122; j >= 0; --j) {
            if ((e.s >> j) & 1) {
                e.s ^= piv[j].s;
                e.w ^= piv[j].w;
            }
        }
        U chk = e.s;
        for (int j = 0; j < 82; ++j)
            if ((e.w >> j) & 1)
                chk ^= col[j < 41 ? f * 41 + j : g * 41 + j - 41];
        assert(chk == col[i]);
        lift[i] = e;
    }
}

pair<int, int> canonical_owner(const array<int, 8> &pw) {
    int first = 0;
    for (int i = 1; i < 8; ++i)
        if (pw[i] > pw[first]) first = i;
    int second = (first == 0) ? 1 : 0;
    for (int i = 0; i < 8; ++i) {
        if (i == first) continue;
        if (pw[i] > pw[second]) second = i;
    }
    return first < second ? make_pair(first, second) : make_pair(second, first);
}

Word canon_orbit(const Word &w, bool nonempty_ext) {
    Word best = w;
    int best_cnt = 1;
    for (int s = 1; s < 41; ++s) {
        Word r{};
        for (int j = 0; j < 8; ++j) r[j] = rot41(w[j], s);
        if (r < best) {
            best = r;
            best_cnt = 1;
        } else if (r == best) {
            ++best_cnt;
        }
    }
    if (nonempty_ext) assert(best_cnt == 1);
    return best;
}

struct OrbitRec {
    Word w;
    uint8_t zero_ext;
    bool operator<(const OrbitRec &o) const {
        return tie(w, zero_ext) < tie(o.w, o.zero_ext);
    }
    bool operator==(const OrbitRec &o) const {
        return w == o.w && zero_ext == o.zero_ext;
    }
};

struct Stats {
    W matches = 0, consistent = 0, solutions = 0;
    W owned_exact = 0, other_exact = 0;
    vector<OrbitRec> orbits;
    void merge(const Stats &o) {
        matches += o.matches;
        consistent += o.consistent;
        solutions += o.solutions;
        owned_exact += o.owned_exact;
        other_exact += o.other_exact;
        orbits.insert(orbits.end(), o.orbits.begin(), o.orbits.end());
    }
};

void check_pair(const Word &a, const Word &b, int t, bool a_any, bool b_any, Stats &st) {
    ++st.matches;
    U s = 0, w = 0;
    int n = 0;
    Word support{};
    for (int j = 0; j < 8; ++j) {
        assert(!(a[j] && b[j]));
        W bits = a[j] | rot41(b[j], t);
        support[j] = bits;
        for (; bits; bits &= bits - 1) {
            const auto &e = lift[41 * j + countr_zero(bits)];
            s ^= e.s;
            w ^= e.w;
            ++n;
        }
    }
    if (s) return;
    ++st.consistent;
    const unsigned ksz = 1u << kernel_basis.size();
    for (unsigned i = 0; i < ksz; ++i) {
        if (i) w ^= kernel_basis[countr_zero(i)];
        ++st.solutions;
        int cost = n + wt128(w);
        if (!cost || cost > threshold) continue;
        Word full = support;
        assert(!full[ff] && !full[gg]);
        full[ff] = W(w) & MASK41;
        full[gg] = W(w >> 41);
        U test = 0;
        for (int j = 0; j < 8; ++j)
            for (W r = full[j]; r; r &= r - 1)
                test ^= col[j * 41 + countr_zero(r)];
        assert(!test);
        if (collect_exact && cost == threshold) {
            array<int, 8> pw{};
            for (int j = 0; j < 8; ++j) pw[j] = popcount(full[j]);
            auto owner = canonical_owner(pw);
            if (owner.first == ff && owner.second == gg) {
                ++st.owned_exact;
                bool nonempty_ext = (n > 0);
                Word rep = nonempty_ext ? canon_orbit(full, true) : full;
                st.orbits.push_back({rep, static_cast<uint8_t>(nonempty_ext ? 0 : 1)});
            } else {
                ++st.other_exact;
            }
            continue;
        }
        cout << "WORD " << cost;
        for (int j = 0; j < 8; ++j)
            for (W r = full[j]; r; r &= r - 1)
                cout << " " << (j * 41 + countr_zero(r));
        cout << endl;
        exit(19);
    }
}

vector<W> sites[2][9];
void build_sites(int d, bool reduced, int p = 0, W bits = 0, int depth = 0) {
    if (depth == d) {
        if (reduced)
            for (int j = 1; j < 41; ++j)
                if (rot41(bits, j) < bits) return;
        sites[reduced][d].push_back(bits);
        return;
    }
    for (int i = p; i <= 41 - (d - depth); ++i) {
        if (depth == 0 && reduced && i > 0) break;
        build_sites(d, reduced, i + 1, bits | (W(1) << i), depth + 1);
    }
}

struct BlockList {
    int pos = 0, deg = 0;
    bool reduced = false;
    vector<W> sums;
    void make(int i, int d, bool norm) {
        if (!sums.empty()) return;
        pos = i; deg = d; reduced = norm;
        auto &s = sites[norm][d];
        if (s.empty()) {
            build_sites(d, norm);
            W c = 1;
            for (int k = 1; k <= d; ++k) c = c * (42 - k) / k;
            assert(s.size() * (norm ? 41 : 1) == c);
        }
        sums.reserve(s.size());
        for (W v : s) {
            W z = 0;
            for (; v; v &= v - 1) z ^= sig[41 * i + countr_zero(v)];
            z |= W(rem_m1(z)) << 41;
            sums.push_back(z);
        }
    }
};
BlockList pool[8][2][9];

struct Product {
    const BlockList *v[8]{};
    int size = 0;
    W start = 0, len = 1;
    bool nonempty = false;
    Product(const string &str, W off) : start(off) {
        assert(str.size() == 8 && str[ff] == '0' && str[gg] == '0');
        int anchor = int(max_element(str.begin(), str.end()) - str.begin());
        int weight = 0;
        for (int i = 0; i < 8; ++i) {
            int d = str[i] - '0';
            assert(d >= 0 && d <= 8);
            if (!d) continue;
            bool norm = (i == anchor);
            assert(norm || d <= 4);
            auto &bl = pool[i][norm][d];
            bl.make(i, d, norm);
            weight += d;
            len *= bl.sums.size();
            v[size++] = &bl;
        }
        nonempty = (weight > 0);
        assert(weight <= 9);
        for (int i = 1; i < size; ++i)
            if (v[i]->sums.size() < v[0]->sums.size() && v[i]->sums.size() >= 20)
                swap(v[0], v[i]);
    }
    W decode(W index, Word &positions) const {
        assert(index >= start && index < start + len);
        index -= start;
        W syn = 0;
        for (int i = 0; i < size; ++i) {
            const auto &l = *v[i];
            W id = index % l.sums.size();
            index /= l.sums.size();
            positions[l.pos] = sites[l.reduced][l.deg][id];
            syn ^= l.sums[id] & MASK41;
        }
        assert(!index);
        return syn;
    }
};

constexpr int BBITS = 12;
constexpr int KBUCK = 1 << BBITS; // 4096 buckets
constexpr W CHUNK = 1ULL << 28;   // 268M queries per chunk (~2.15 GiB rightBins)
struct Item { unsigned key, id; };
static_assert(sizeof(Item) == 8 && sizeof(unsigned) == 4);

struct Bins {
    vector<Item> part[KBUCK];
    void reset(W n) {
        for (auto &a : part) {
            a.clear();
            a.reserve(16 + n / KBUCK + n / (8 * KBUCK));
        }
    }
    inline void put(W s, unsigned id) {
        int t = orient[s >> 41];
        W x = s & MASK41;
        W y = t ? rot41(x, t) : canon_det(x);
        W fp = (y * 0x9e3779b97f4a7c15ULL) >> 20; // 44-bit: 12-bit bin + 32-bit key
        part[fp & (KBUCK - 1)].push_back({unsigned(fp >> BBITS), id});
    }
};

Bins leftBins, rightBins;
vector<Product> table;
int num_threads = 1;

void compare_hit(const Product &query, W u, unsigned v, Stats &st) {
    auto it = upper_bound(table.begin(), table.end(), v,
                          [](unsigned j, const Product &p) { return j < p.start; });
    assert(it != table.begin());
    const Product &stored = *(--it);
    Word a{}, b{};
    W x = query.decode(u, a);
    W y = stored.decode(v, b);
    int a1 = orient[fast_rem(x)];
    int b1 = orient[fast_rem(y)];
    bool a_any = query.nonempty, b_any = stored.nonempty;
    if (a1 && b1) {
        int t = (b1 - a1 + 41) % 41;
        if ((!a_any || !b_any) && t != 0) {
            // Still valid check: if one side is empty, any rotation gives the same orbit.
            if (x == rot41(y, t)) check_pair(a, b, 0, a_any, b_any, st);
        } else if (x == rot41(y, t)) {
            check_pair(a, b, t, a_any, b_any, st);
        }
    } else {
        if (!a_any || !b_any) {
            if (x == y) check_pair(a, b, 0, a_any, b_any, st);
        } else {
            for (int t = 0; t < 41; ++t)
                if (x == rot41(y, t)) check_pair(a, b, t, a_any, b_any, st);
        }
    }
}

void join_range(const Product &query, W base, int b_start, int b_end, Stats &st) {
    vector<W> leftSeen, rightSeen;
    vector<Item> keep, slots;
    for (int b = b_start; b < b_end; ++b) {
        const auto &l = leftBins.part[b];
        const auto &r = rightBins.part[b];
        if (l.empty() || r.empty()) continue;
        unsigned size = clamp(bit_ceil(unsigned(l.size())), 32u, 131072u);
        unsigned mask = size - 1;
        leftSeen.assign(size, 0);
        rightSeen.assign(size, 0);
        auto h = [&](unsigned x) { return (x >> 6) & mask; };
        auto bit = [](unsigned x) { return (W(1) << (x & 63)) | (W(1) << (x >> 26)); };
        for (Item x : l) leftSeen[h(x.key)] |= bit(x.key);
        keep.clear();
        for (Item x : r) {
            W m = bit(x.key);
            if ((leftSeen[h(x.key)] & m) == m) {
                keep.push_back(x);
                rightSeen[h(x.key)] |= m;
            }
        }
        if (keep.empty()) continue;
        unsigned cap = bit_ceil(unsigned(keep.size() * 3 + 1));
        slots.assign(cap, {0, ~0u});
        auto bin = [&](unsigned x) { return (x * 2654435761u) & (cap - 1); };
        for (Item a : keep) {
            unsigned j = bin(a.key);
            while (slots[j].id != ~0u) j = (j + 1) & (cap - 1);
            slots[j] = a;
        }
        for (Item a : l) {
            W m = bit(a.key);
            if ((rightSeen[h(a.key)] & m) == m) {
                unsigned j = bin(a.key);
                while (slots[j].id != ~0u) {
                    if (slots[j].key == a.key)
                        compare_hit(query, base + slots[j].id, a.id, st);
                    j = (j + 1) & (cap - 1);
                }
            }
        }
    }
}

void join_all(const Product &query, W base, Stats &st) {
    if (num_threads <= 1 || query.len < 1000000) {
        join_range(query, base, 0, KBUCK, st);
        return;
    }
    int T = min(num_threads, 32);
    vector<Stats> local(T);
    vector<thread> th;
    th.reserve(T);
    for (int t = 0; t < T; ++t) {
        int b0 = (KBUCK * t) / T;
        int b1 = (KBUCK * (t + 1)) / T;
        th.emplace_back([&, b0, b1, t]() { join_range(query, base, b0, b1, local[t]); });
    }
    for (auto &x : th) x.join();
    for (int t = 0; t < T; ++t) st.merge(local[t]);
}

template <bool probe>
struct Generator {
    const Product &p;
    Bins &bins;
    Stats &st;
    W pos = 0, base = 0;
    void emit(W syn) {
        if constexpr (probe) {
            if (pos - base == CHUNK) {
                join_all(p, base, st);
                base = pos;
                bins.reset(min(CHUNK, p.len - pos));
            }
        }
        bins.put(syn, unsigned(p.start + pos - base));
        ++pos;
    }
    void rec(int n, W syn) {
        if (!n) { emit(syn); return; }
        const auto &a = p.v[n - 1]->sums;
        if (n == 1) {
            for (W x : a) emit(x ^ syn);
        } else {
            for (W x : a) rec(n - 1, x ^ syn);
        }
    }
    void run() {
        rec(p.size, 0);
        assert(pos == p.len);
        if constexpr (probe) join_all(p, base, st);
    }
};

int main(int argc, char **argv) {
    // Args: threshold f g [lo hi] [--collect] [--threads T]
    assert(argc >= 4);
    threshold = stoi(argv[1]);
    assert(threshold >= 1 && threshold <= 24);
    int f = stoi(argv[2]), g = stoi(argv[3]);
    assert(0 <= f && f < g && g < 8);
    int lo = 0, hi = 10000000;
    int argi = 4;
    if (argi + 1 < argc && argv[argi][0] != '-') {
        lo = stoi(argv[argi]);
        hi = stoi(argv[argi + 1]);
        argi += 2;
    }
    for (; argi < argc; ++argi) {
        string a = argv[argi];
        if (a == "--collect") collect_exact = 1;
        else if (a == "--threads" && argi + 1 < argc) num_threads = stoi(argv[++argi]);
        else assert(false && "Unknown flag");
    }
    assert(lo >= 0 && lo < hi && num_threads >= 1);
    init_tables();
    prepare_pair(f, g);
    ifstream file("plan" + to_string(threshold) + ".txt");
    assert(file);
    string line;
    int idx = 0;
    W queries = 0, inserts = 0, batches = 0;
    Stats total_st;
    auto t0 = chrono::steady_clock::now();
    while (getline(file, line)) {
        istringstream in(line);
        int i, j, n;
        W q, c;
        string s;
        assert(in >> i >> j >> q >> c >> s >> n);
        if (i != f || j != g) continue;
        ++idx;
        if (idx <= lo || idx > hi) continue;
        assert(n > 0 && c < ~0u);
        table.clear();
        W offset = 0;
        Product query(s, 0);
        assert(query.len == q);
        leftBins.reset(c);
        for (int r = 0; r < n; ++r) {
            string z;
            assert(in >> z);
            for (int u = 0; u < 8; ++u) assert(z[u] == '0' || s[u] == '0');
            table.emplace_back(z, offset);
            offset += table.back().len;
            assert(offset <= c);
            Generator<false>{table.back(), leftBins, total_st}.run();
        }
        in >> ws;
        assert(in.eof() && offset == c);
        rightBins.reset(min(CHUNK, q));
        Generator<true>{query, rightBins, total_st}.run();
        queries += q;
        inserts += c;
        ++batches;
        if (batches % 20 == 0)
            cerr << f << " " << g << " " << batches << " " << queries << " " << inserts << " "
                 << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << endl;
    }
    assert(batches > 0);
    if (collect_exact) {
        sort(total_st.orbits.begin(), total_st.orbits.end());
        auto it = unique(total_st.orbits.begin(), total_st.orbits.end());
        assert(it == total_st.orbits.end()); // strict unique ownership within shard
    }
    cout << f << " " << g << " " << batches << " " << queries << " " << inserts << " "
         << total_st.matches << " " << total_st.consistent << " " << total_st.solutions;
    if (collect_exact) {
        cout << " " << total_st.owned_exact << " " << total_st.other_exact << " "
             << total_st.orbits.size() << "\n";
        for (const auto &rec : total_st.orbits) {
            cout << "ORBIT " << int(rec.zero_ext);
            for (int j = 0; j < 8; ++j)
                for (W r = rec.w[j]; r; r &= r - 1)
                    cout << " " << (j * 41 + countr_zero(r));
            cout << "\n";
        }
    } else {
        cout << "\n";
    }
    return 0;
}
