// PC-90087 (TN_576_2): early sizes s = 1..7 with padded targets and 128-bit syndromes/ordering masks.
// Flattens (target, free_set) across all OpenMP threads and uses O(pool)-clear 512K-bucket hash table.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using U = __uint128_t;
using W = std::uint64_t;
using Mask = unsigned;

void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) { return std::popcount(s); }
Mask bit(int i) { return 1u << i; }
constexpr int L = 16;
constexpr int b = 9;
int m, logical_bits, bound;
std::vector<std::array<int, L>> perms;

bool representative(Mask s) {
    for (const auto& p : perms) {
        Mask out = 0;
        for (int i = 0; i < m; ++i)
            if (s & bit(i)) out |= bit(p[i]);
        if (out < s) return false;
    }
    return true;
}

struct Edge { int u, v, a, b, tag; };
struct Row {
    U syn = 0;
    W x = 0, y = 0, z = 0, last = 0;
    unsigned tag = 0;
    Row operator+(Row r) const {
        return {syn ^ r.syn, x ^ r.x, y ^ r.y, z ^ r.z, last ^ r.last, tag ^ r.tag};
    }
    int weight() const {
        return std::popcount(x) + std::popcount(y) + std::popcount(z) + std::popcount(last);
    }
};
struct Word { Row r; int w; Mask sources; U ordered; };

struct Solver {
    std::array<Row, 108> pivot{};
    std::vector<Row> nulls;
    unsigned reachable = 0;
    int width;
    explicit Solver(int width_) : width(width_) { require(width <= 108); }
    void insert(Row r) {
        for (int k = width - 1; k >= 0; --k)
            if ((r.syn >> k) & 1) {
                if (!pivot[k].syn) { pivot[k] = r; return; }
                r = r + pivot[k];
            }
        require(!r.syn);
        reachable |= r.tag;
        nulls.push_back(r);
    }
    void source(const std::vector<Edge>& edges, int slot) {
        std::array<int, 16> basis{};
        std::array<Row, 16> data{};
        require(edges.size() <= 36 && slot < 4);
        for (unsigned i = 0; i < edges.size(); ++i) {
            auto e = edges[i];
            int a = e.a;
            Row r;
            r.syn = U(e.b) << (b * e.v);
            r.tag = e.tag;
            if (slot == 0) r.x = W(1) << i;
            if (slot == 1) r.y = W(1) << i;
            if (slot == 2) r.z = W(1) << i;
            if (slot == 3) r.last = W(1) << i;
            bool independent = false;
            for (int k = b - 1; k >= 0; --k)
                if ((a >> k) & 1) {
                    if (!basis[k]) {
                        basis[k] = a; data[k] = r; independent = true; break;
                    }
                    a ^= basis[k]; r = r + data[k];
                }
            if (!independent) { require(a == 0); insert(r); }
        }
    }
    Row project(Row r) const {
        for (int k = width - 1; k >= 0; --k)
            if ((r.syn >> k) & 1) r = r + pivot[k];
        return r;
    }
};

struct Stats {
    W systems = 0, fits = 0, assignments = 0, logical = 0, boundary = 0;
    int dim = 0;
    void test(const Solver& s, Row r, int cost) {
        if (r.syn) return;
        if (!(r.tag | s.reachable)) return;
        ++fits;
        require(s.nulls.size() < 48);
        W n = W(1) << s.nulls.size();
        require(assignments <= std::numeric_limits<W>::max() - n);
        assignments += n;
        for (W i = 0; i < n; ++i) {
            if (i) r = r + s.nulls[std::countr_zero(i)];
            if (r.tag) {
                int weight = cost + r.weight();
                if (weight <= bound) ++logical;
                if (weight == bound + 1) ++boundary;
            }
        }
    }
};

void words(const std::vector<Edge>& a, int i, int lim, int w,
           int syn, Word p, std::vector<Word>& out) {
    if (w && !syn) {
        require(w >= 3);
        p.w = w;
        out.push_back(p);
    }
    if (w == lim) return;
    for (int j = i; j < int(a.size()); ++j) {
        auto e = a[j];
        auto q = p;
        q.r.syn ^= U(e.b) << (b * e.v);
        q.r.tag ^= e.tag;
        words(a, j + 1, lim, w + 1, syn ^ e.a, q, out);
    }
}

struct Table {
    static constexpr int H = 1 << 19;
    struct Node { Word val; int prev; };
    std::vector<int> head, touched;
    std::vector<Node> pool;
    std::vector<unsigned> tag;
    Table() : head(H, -1), tag(H) {}
    void clear() {
        for (int k : touched) head[k] = -1;
        touched.clear();
        pool.clear();
    }
    static int hash(U key) {
        W x = W(key) * 0x9e3779b97f4a7c15ULL + W(key >> 64) * 0xd1b54a32d192ed03ULL;
        return int(x >> (64 - 19));
    }
    void put(const Word& p) {
        int k = hash(p.r.syn);
        if (head[k] < 0) {
            tag[k] = p.r.tag;
            touched.push_back(k);
        } else if (tag[k] != p.r.tag) {
            tag[k] = 256;
        }
        pool.push_back({p, head[k]});
        head[k] = int(pool.size() - 1);
    }
    void query(const Word& p, const Solver& s, Stats& st) const {
        int j = hash(p.r.syn);
        if (head[j] < 0) return;
        if (!s.reachable && tag[j] == p.r.tag) return;
        for (int i = head[j]; i >= 0; i = pool[i].prev) {
            const auto& q = pool[i].val;
            if (p.ordered < (q.ordered & -q.ordered) && !(q.sources & p.sources) && q.r.syn == p.r.syn)
                st.test(s, q.r + p.r, p.w + q.w);
        }
    }
};

using Lists = std::array<std::vector<Word>, L>;
template <class Fun>
void groups(const Lists& a, int n, int cap, Fun emit) {
    for (int i = 0; i < m; ++i)
        for (const auto& u : a[i]) {
            if (n == 1) { if (u.w <= cap) emit(u); continue; }
            for (int j = i + 1; j < m; ++j)
                for (const auto& v : a[j]) {
                    int w = u.w + v.w;
                    if (w > cap) continue;
                    Word p{u.r + v.r, w, u.sources | v.sources, u.ordered | v.ordered};
                    if (n == 2) { emit(p); continue; }
                }
        }
}

struct Plan { int size, free, limit, n1, c1, n2, c2; };

void run(const std::vector<Edge>& edges, char sector, Plan p, bool flip) {
    auto start = std::chrono::steady_clock::now();
    std::vector<Mask> targets, free_sets;
    for (Mask s = 0; s < bit(m); ++s) {
        if (pop(s) == p.size - int(flip) && representative(s)) targets.push_back(s);
        if (pop(s) == p.free) free_sets.push_back(s);
    }

    struct TargetData {
        std::array<std::vector<Edge>, L> allowed;
        Lists raw;
    };
    std::vector<TargetData> tdata(targets.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (int it = 0; it < int(targets.size()); ++it) {
        Mask t = targets[it];
        for (auto e : edges)
            if (t & bit(e.v)) {
                e.v = pop(t & (bit(e.v) - 1));
                tdata[it].allowed[e.u].push_back(e);
            }
        if (p.n1) {
            for (int i = 0; i < m; ++i)
                words(tdata[it].allowed[i], 0, p.limit, 0, 0, Word{{}, 0, bit(i), bit(i)}, tdata[it].raw[i]);
        }
    }

    W total_tasks = W(targets.size()) * W(free_sets.size());
    Stats total;
#pragma omp parallel
    {
        Stats st;
        Table table;
        Lists a1, a2;
#pragma omp for schedule(dynamic, 64)
        for (W task = 0; task < total_tasks; ++task) {
            int it = int(task / free_sets.size());
            int fi = int(task % free_sets.size());
            Mask f = free_sets[fi];
            ++st.systems;
            Solver s(p.size * b);
            int slot = 0;
            for (int i = 0; i < m; ++i)
                if (f & bit(i)) s.source(tdata[it].allowed[i], slot++);
            st.dim = std::max(st.dim, int(s.nulls.size()));
            if (!p.n1) {
                st.test(s, {}, 0);
                continue;
            }
            for (int i = 0; i < m; ++i) {
                a1[i].clear();
                a2[i].clear();
                if (f & bit(i)) continue;
                for (auto x : tdata[it].raw[i]) {
                    x.ordered = U(1) << (i + m * (p.limit - x.w));
                    int greater = std::popcount(f >> (i + 1));
                    if (x.w * 4 + 3 * (p.size - 4) + (3 - greater) > bound) continue;
                    bool u = x.w <= p.c1 - (p.n1 - 1) * 3;
                    bool v = x.w <= p.c2 - (p.n2 - 1) * 3;
                    if (!(u || v)) continue;
                    x.r = s.project(x.r);
                    if (u) a1[i].push_back(x);
                    if (v) a2[i].push_back(x);
                }
            }
            table.clear();
            groups(a2, p.n2, p.c2, [&](const Word& x) { table.put(x); });
            groups(a1, p.n1, p.c1, [&](const Word& x) { table.query(x, s, st); });
        }
#pragma omp critical
        {
            total.systems += st.systems;
            total.fits += st.fits;
            require(total.assignments <= std::numeric_limits<W>::max() - st.assignments);
            total.assignments += st.assignments;
            total.logical += st.logical;
            total.boundary += st.boundary;
            total.dim = std::max(total.dim, st.dim);
        }
    }
    std::cerr << sector << " size " << p.size << " flip " << flip << " seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << std::endl;
    const Stats& st = total;
    require(st.systems == targets.size() * free_sets.size());
    std::cout << sector << " " << bound << " " << p.size << " " << (flip ? 'R' : 'L') << " "
              << st.systems << " " << st.dim << " " << st.fits << " " << st.assignments << " "
              << st.logical << " " << st.boundary << std::endl;
}

void audit(const std::vector<Edge>& edges) {
    for (const Edge& e : edges) {
        require(0 <= e.u && e.u < m && 0 <= e.v && e.v < m);
        require(0 < e.a && e.a < 512 && 0 < e.b && e.b < 512);
        require(0 <= e.tag && e.tag < (1 << logical_bits));
    }
    for (int i = 0; i < m; ++i) {
        std::array<bool, 512> a{}, c{};
        int na = 0, nc = 0;
        for (auto e : edges) {
            if (e.u == i) { require(!a[e.a]); a[e.a] = true; ++na; }
            if (e.v == i) { require(!c[e.b]); c[e.b] = true; ++nc; }
        }
        require(na == 36 && nc == 36);
    }
    for (const auto& p : perms) {
        for (int i = 0; i < 36 * m; ++i) {
            auto e = edges[i], f = edges[i - i % m + p[i % m]];
            require(f.u == p[e.u] && f.v == p[e.v] && e.a == f.a && e.b == f.b);
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    require(argc == 5);
    std::ifstream in(argv[1]);
    require(bool(in >> m >> logical_bits));
    require(m == 16 && logical_bits == 2);
    perms.resize(m);
    for (auto& p : perms) {
        Mask used = 0;
        for (int j = 0; j < m; ++j) {
            require(bool(in >> p[j]) && p[j] >= 0 && p[j] < m);
            used |= bit(p[j]);
        }
        require(used == bit(m) - 1);
    }
    std::cout << "sector bound size src systems max_dim active_matches assignments at_or_below next_weight\n";
    for (char sector : {'X', 'Z'}) {
        std::vector<Edge> edges(36 * m);
        for (auto& e : edges) require(bool(in >> e.u >> e.v >> e.a >> e.b >> e.tag));
        audit(edges);
        if (std::string(argv[4]).find(sector) == std::string::npos) continue;
        bound = 36;
        for (Plan p : {Plan{4, 4, 0, 0, 0, 0, 0},
                       Plan{5, 3, 8, 1, 8, 1, 7},
                       Plan{6, 3, 7, 1, 7, 2, 12},
                       Plan{7, 3, 6, 2, 12, 2, 10}}) {
            if (p.size < std::stoi(argv[2]) || p.size > std::stoi(argv[3])) continue;
            auto rev = edges;
            for (auto& e : rev) { std::swap(e.u, e.v); std::swap(e.a, e.b); }
            run(edges, sector, p, 0);
            if (p.size > 4) run(rev, sector, p, 1);
        }
    }
}
