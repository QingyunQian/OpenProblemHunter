// First noncontractible cycle in the 3D periodic Poisson Boolean model
// with power-law radius density nu_alpha(dr) = alpha * (1 - r)^(alpha - 1) dr on [0, 1].
// Supports arbitrary alpha > 0 and box side L >= 3.0 (so 2*R_max = 2 < L guarantees
// unique minimum-image overlap), plus --crosscheck brute-force BFS verification.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <queue>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::array<int, 3>;

struct Node {
    double x[3], r;
    int parent, size, next;
    Vec lift;
};

struct TorusBox {
    double L;
    int M;
    double h;
    double max_r;
    std::vector<int> head;
    std::vector<Node> v;

    TorusBox(double side, int cells)
        : L(side), M(cells), h(side / cells), max_r(0.0),
          head(cells * cells * cells, -1) {
        if (L < 3.0) throw std::runtime_error("Require L >= 3.0 so 2*R_max < L");
        if (M < 3) throw std::runtime_error("Require M >= 3");
    }

    int cell_idx(int i, int j, int k) const {
        auto wrap = [&](int a) {
            int r = a % M;
            return r < 0 ? r + M : r;
        };
        return (wrap(i) * M + wrap(j)) * M + wrap(k);
    }

    int root(int a) {
        int p = v[a].parent;
        if (a == p) return a;
        int t = root(p);
        for (int d = 0; d < 3; d++) v[a].lift[d] += v[p].lift[d];
        return v[a].parent = t;
    }

    bool link(int a, int b, Vec o) {
        int i = root(a), j = root(b);
        for (int d = 0; d < 3; d++) o[d] += v[a].lift[d] - v[b].lift[d];
        if (i == j) return o != Vec{0, 0, 0};
        if (v[i].size < v[j].size) {
            std::swap(i, j);
            for (int &k : o) k = -k;
        }
        v[j].parent = i;
        v[j].lift = o;
        v[i].size += v[j].size;
        return false;
    }

    bool put(Node a) {
        int n = int(v.size());
        a.parent = n;
        a.size = 1;
        a.lift = Vec{0, 0, 0};
        v.push_back(a);

        double reach = a.r + max_r;
        int span = int(std::ceil(reach / h));
        if (span > M / 2) span = M / 2;

        int ci = int(std::floor(a.x[0] / h));
        int cj = int(std::floor(a.x[1] / h));
        int ck = int(std::floor(a.x[2] / h));
        if (ci >= M) ci = M - 1;
        if (cj >= M) cj = M - 1;
        if (ck >= M) ck = M - 1;

        // Avoid double-scanning wrapped cells when 2*span + 1 >= M
        int lo = -span, hi = span;
        if (2 * span + 1 >= M) {
            lo = 0;
            hi = M - 1;
            ci = 0;
            cj = 0;
            ck = 0;
        }

        for (int di = lo; di <= hi; di++) {
            for (int dj = lo; dj <= hi; dj++) {
                for (int dk = lo; dk <= hi; dk++) {
                    int idx = cell_idx(ci + di, cj + dj, ck + dk);
                    for (int m = head[idx]; m >= 0; m = v[m].next) {
                        const auto &b = v[m];
                        double dx = b.x[0] - a.x[0];
                        double dy = b.x[1] - a.x[1];
                        double dz = b.x[2] - a.x[2];
                        Vec o{0, 0, 0};
                        if (dx > 0.5 * L) { dx -= L; o[0] = -1; }
                        else if (dx < -0.5 * L) { dx += L; o[0] = 1; }
                        if (dy > 0.5 * L) { dy -= L; o[1] = -1; }
                        else if (dy < -0.5 * L) { dy += L; o[1] = 1; }
                        if (dz > 0.5 * L) { dz -= L; o[2] = -1; }
                        else if (dz < -0.5 * L) { dz += L; o[2] = 1; }
                        double rs = a.r + b.r;
                        if (dx * dx + dy * dy + dz * dz <= rs * rs) {
                            // b's lifted image relative to a has offset o
                            if (link(n, m, o)) return true;
                        }
                    }
                }
            }
        }
        int home = cell_idx(int(std::floor(a.x[0] / h)),
                            int(std::floor(a.x[1] / h)),
                            int(std::floor(a.x[2] / h)));
        v[n].next = head[home];
        head[home] = n;
        if (a.r > max_r) max_r = a.r;
        return false;
    }
};

// Independent brute-force minimum-image BFS winding detector for verification.
bool brute_wraps(const std::vector<std::array<double, 4>> &balls, double L) {
    int n = int(balls.size());
    std::vector<int> seen(n, 0);
    std::vector<Vec> coord(n, Vec{0, 0, 0});
    for (int s = 0; s < n; s++) {
        if (seen[s]) continue;
        std::queue<int> q;
        seen[s] = 1;
        q.push(s);
        while (!q.empty()) {
            int a = q.front();
            q.pop();
            for (int b = 0; b < n; b++) {
                if (b == a) continue;
                double dx = balls[b][0] - balls[a][0];
                double dy = balls[b][1] - balls[a][1];
                double dz = balls[b][2] - balls[a][2];
                Vec o{0, 0, 0};
                if (dx > 0.5 * L) { dx -= L; o[0] = -1; }
                else if (dx < -0.5 * L) { dx += L; o[0] = 1; }
                if (dy > 0.5 * L) { dy -= L; o[1] = -1; }
                else if (dy < -0.5 * L) { dy += L; o[1] = 1; }
                if (dz > 0.5 * L) { dz -= L; o[2] = -1; }
                else if (dz < -0.5 * L) { dz += L; o[2] = 1; }
                double rs = balls[a][3] + balls[b][3];
                if (dx * dx + dy * dy + dz * dz <= rs * rs) {
                    Vec nxt{coord[a][0] + o[0], coord[a][1] + o[1], coord[a][2] + o[2]};
                    if (!seen[b]) {
                        seen[b] = 1;
                        coord[b] = nxt;
                        q.push(b);
                    } else if (coord[b] != nxt) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

int run_crosscheck() {
    for (double alpha : {1.0, 5.0, 12.0}) {
        double L = (alpha == 1.0) ? 5.0 : 3.2;
        double reff = std::cbrt(6.0 / ((alpha + 1.0) * (alpha + 2.0) * (alpha + 3.0)));
        int M = std::max(3, std::min(16, int(std::floor(L / (2.0 * reff)))));
        std::mt19937_64 gen(900100ULL + uint64_t(alpha * 100));
        auto unif = [&]() { return ((gen() >> 12) + 0.5) * 0x1p-52; };
        for (int rep = 0; rep < 12; rep++) {
            TorusBox box(L, M);
            std::vector<std::array<double, 4>> balls;
            for (;;) {
                Node a{};
                for (int d = 0; d < 3; d++) a.x[d] = unif() * L;
                a.r = 1.0 - std::pow(unif(), 1.0 / alpha);
                bool hit = box.put(a);
                balls.push_back({a.x[0], a.x[1], a.x[2], a.r});
                if (hit) {
                    if (brute_wraps(std::vector<std::array<double, 4>>(balls.begin(), balls.end() - 1), L))
                        throw std::runtime_error("crosscheck: false positive (wrapped before stop)");
                    if (!brute_wraps(balls, L))
                        throw std::runtime_error("crosscheck: false negative (did not wrap at stop)");
                    break;
                }
            }
        }
        std::cout << "CROSSCHECK alpha=" << alpha << " L=" << L << " M=" << M << " 12/12 PASS\n";
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--crosscheck") {
        return run_crosscheck();
    }
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " --crosscheck | <alpha> <L> <trials> <seed>\n";
        return 1;
    }
    double alpha = std::stod(argv[1]);
    double L = std::stod(argv[2]);
    int trials = std::stoi(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    double reff = std::cbrt(6.0 / ((alpha + 1.0) * (alpha + 2.0) * (alpha + 3.0)));
    int M = std::max(3, std::min(42, int(std::floor(L / (2.0 * reff)))));
    double vol = L * L * L;

    std::mt19937_64 gen(seed);
    auto unif = [&]() { return ((gen() >> 12) + 0.5) * 0x1p-52; };
    std::cout << std::setprecision(12);
    for (int rep = 0; rep < trials; rep++) {
        TorusBox box(L, M);
        double clock = 0.0;
        for (;;) {
            clock -= std::log(unif());
            Node a{};
            for (int d = 0; d < 3; d++) a.x[d] = unif() * L;
            a.r = 1.0 - std::pow(unif(), 1.0 / alpha);
            if (box.put(a)) break;
        }
        std::cout << alpha << " " << L << " " << rep << " " << box.v.size() << " " << (clock / vol) << "\n";
    }
    return 0;
}
