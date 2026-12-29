#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

struct Vec2 { double x, y; };

struct PolyVert {
    double x, y;
    int edge_id; // neighbor id of edge starting at this vertex -> next vertex
};

// Exact half-plane clipping: keep x*nx + y*ny <= rhs
static void clip_poly(std::vector<PolyVert>& poly, double nx, double ny, double rhs, int nid) {
    if (poly.empty()) return;
    std::vector<PolyVert> out;
    out.reserve(poly.size() + 2);
    int m = static_cast<int>(poly.size());
    for (int i = 0; i < m; ++i) {
        const PolyVert& A = poly[i];
        const PolyVert& B = poly[(i + 1) % m];
        double da = A.x * nx + A.y * ny - rhs;
        double db = B.x * nx + B.y * ny - rhs;
        bool ina = (da <= 1e-12);
        bool inb = (db <= 1e-12);
        if (ina && inb) {
            out.push_back(A);
        } else if (ina && !inb) {
            out.push_back(A);
            double t = da / (da - db);
            out.push_back({A.x + t * (B.x - A.x), A.y + t * (B.y - A.y), nid});
        } else if (!ina && inb) {
            double t = da / (da - db);
            out.push_back({A.x + t * (B.x - A.x), A.y + t * (B.y - A.y), A.edge_id});
        }
    }
    poly.swap(out);
}

struct VorCell {
    std::vector<int> nbrs;
    std::vector<double> lens;
    double area = 0.0;
    double psi6_re = 0.0, psi6_im = 0.0;
    double wpsi6_re = 0.0, wpsi6_im = 0.0;
    int coord = 0;
};

static void compute_voronoi(int N, double Lx, double Ly,
                            const double* px, const double* py,
                            std::vector<VorCell>& cells) {
    cells.resize(N);
    double a0 = std::sqrt(2.0 * Lx * Ly / (std::sqrt(3.0) * N));
    double rcell = std::max(2.2 * a0, 1.0);
    int cx = std::max(3, static_cast<int>(Lx / rcell));
    int cy = std::max(3, static_cast<int>(Ly / rcell));
    std::vector<std::vector<int>> grid(cx * cy);
    for (int i = 0; i < N; ++i) {
        int ix = std::min(cx - 1, std::max(0, static_cast<int>(px[i] / Lx * cx)));
        int iy = std::min(cy - 1, std::max(0, static_cast<int>(py[i] / Ly * cy)));
        grid[iy * cx + ix].push_back(i);
    }

    struct NbrCand { double d2, dx, dy; int j; };
    std::vector<NbrCand> cand;
    cand.reserve(128);
    std::vector<PolyVert> poly;
    poly.reserve(16);

    for (int i = 0; i < N; ++i) {
        int ix = std::min(cx - 1, std::max(0, static_cast<int>(px[i] / Lx * cx)));
        int iy = std::min(cy - 1, std::max(0, static_cast<int>(py[i] / Ly * cy)));

        double R0 = 0.5 * std::min(Lx, Ly);
        bool done = false;
        int search_rad = 1;
        while (!done) {
            cand.clear();
            if (2 * search_rad + 1 >= std::min(cx, cy)) {
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = px[j] - px[i], dy = py[j] - py[i];
                    if (dx > 0.5 * Lx) dx -= Lx;
                    if (dx < -0.5 * Lx) dx += Lx;
                    if (dy > 0.5 * Ly) dy -= Ly;
                    if (dy < -0.5 * Ly) dy += Ly;
                    cand.push_back({dx * dx + dy * dy, dx, dy, j});
                }
                done = true;
            } else {
                for (int ddy = -search_rad; ddy <= search_rad; ++ddy) {
                    int ny_c = (iy + ddy % cy + cy) % cy;
                    for (int ddx = -search_rad; ddx <= search_rad; ++ddx) {
                        int nx_c = (ix + ddx % cx + cx) % cx;
                        for (int j : grid[ny_c * cx + nx_c]) {
                            if (j == i) continue;
                            double dx = px[j] - px[i], dy = py[j] - py[i];
                            if (dx > 0.5 * Lx) dx -= Lx;
                            if (dx < -0.5 * Lx) dx += Lx;
                            if (dy > 0.5 * Ly) dy -= Ly;
                            if (dy < -0.5 * Ly) dy += Ly;
                            cand.push_back({dx * dx + dy * dy, dx, dy, j});
                        }
                    }
                }
            }
            std::sort(cand.begin(), cand.end(), [](const NbrCand& a, const NbrCand& b) {
                return a.d2 < b.d2;
            });

            poly.clear();
            poly.push_back({-R0, -R0, -1});
            poly.push_back({ R0, -R0, -1});
            poly.push_back({ R0,  R0, -1});
            poly.push_back({-R0,  R0, -1});

            double rmax2 = 2.0 * R0 * R0;
            for (const auto& c : cand) {
                if (c.d2 > 4.0 * rmax2 + 1e-9) break;
                clip_poly(poly, c.dx, c.dy, 0.5 * c.d2, c.j);
                rmax2 = 0.0;
                for (const auto& v : poly) rmax2 = std::max(rmax2, v.x * v.x + v.y * v.y);
            }
            double min_search_dist = search_rad * std::min(Lx / cx, Ly / cy);
            bool touched_box = false;
            for (const auto& v : poly) if (v.edge_id < 0) touched_box = true;
            if (!touched_box && (done || 2.0 * std::sqrt(rmax2) < min_search_dist)) {
                done = true;
            } else {
                ++search_rad;
            }
        }

        VorCell& vc = cells[i];
        vc.nbrs.clear();
        vc.lens.clear();
        double area2 = 0.0;
        double sum_re = 0.0, sum_im = 0.0;
        double wsum_re = 0.0, wsum_im = 0.0, wtot = 0.0;
        int m = static_cast<int>(poly.size());
        for (int k = 0; k < m; ++k) {
            const PolyVert& A = poly[k];
            const PolyVert& B = poly[(k + 1) % m];
            area2 += A.x * B.y - B.x * A.y;
            double elen = std::hypot(B.x - A.x, B.y - A.y);
            if (elen > 1e-8 && A.edge_id >= 0) {
                int j = A.edge_id;
                double dx = px[j] - px[i], dy = py[j] - py[i];
                if (dx > 0.5 * Lx) dx -= Lx;
                if (dx < -0.5 * Lx) dx += Lx;
                if (dy > 0.5 * Ly) dy -= Ly;
                if (dy < -0.5 * Ly) dy += Ly;
                double ang = 6.0 * std::atan2(dy, dx);
                double ca = std::cos(ang), sa = std::sin(ang);
                vc.nbrs.push_back(j);
                vc.lens.push_back(elen);
                sum_re += ca; sum_im += sa;
                wsum_re += elen * ca; wsum_im += elen * sa;
                wtot += elen;
            }
        }
        vc.area = 0.5 * std::fabs(area2);
        vc.coord = static_cast<int>(vc.nbrs.size());
        if (vc.coord > 0) {
            vc.psi6_re = sum_re / vc.coord;
            vc.psi6_im = sum_im / vc.coord;
        }
        if (wtot > 0.0) {
            vc.wpsi6_re = wsum_re / wtot;
            vc.wpsi6_im = wsum_im / wtot;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: analyze_traj <traj.bin> [--skip F] [--out prefix]\n";
        return 1;
    }
    std::string fname = argv[1];
    int skip_frames = 0;
    std::string out_prefix = "";
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--skip") skip_frames = std::stoi(argv[++i]);
        else if (a == "--out") out_prefix = argv[++i];
    }

    std::ifstream in(fname, std::ios::binary);
    if (!in) { std::cerr << "Cannot open " << fname << "\n"; return 1; }
    int32_t N = 0, nframes = 0;
    double Lx = 0, Ly = 0, dt_snap = 0;
    in.read(reinterpret_cast<char*>(&N), sizeof(int32_t));
    in.read(reinterpret_cast<char*>(&Lx), sizeof(double));
    in.read(reinterpret_cast<char*>(&Ly), sizeof(double));
    in.read(reinterpret_cast<char*>(&dt_snap), sizeof(double));
    in.read(reinterpret_cast<char*>(&nframes), sizeof(int32_t));

    if (nframes <= skip_frames) {
        std::cerr << "Too few frames: " << nframes << " <= skip " << skip_frames << "\n";
        return 1;
    }
    int F = nframes - skip_frames;
    double phi = N * PI / (Lx * Ly);
    double a0 = std::sqrt(2.0 * PI / (std::sqrt(3.0) * phi));

    // Read all frames after skip
    std::vector<double> times(F);
    std::vector<std::vector<double>> all_px(F, std::vector<double>(N));
    std::vector<std::vector<double>> all_py(F, std::vector<double>(N));
    std::vector<std::vector<double>> all_ux(F, std::vector<double>(N));
    std::vector<std::vector<double>> all_uy(F, std::vector<double>(N));
    std::vector<std::vector<double>> all_vx(F, std::vector<double>(N));
    std::vector<std::vector<double>> all_vy(F, std::vector<double>(N));

    size_t frame_bytes = sizeof(double) * (1 + 6 * static_cast<size_t>(N));
    in.seekg(sizeof(int32_t) * 2 + sizeof(double) * 3 + skip_frames * frame_bytes, std::ios::beg);
    for (int f = 0; f < F; ++f) {
        in.read(reinterpret_cast<char*>(&times[f]), sizeof(double));
        in.read(reinterpret_cast<char*>(all_px[f].data()), sizeof(double) * N);
        in.read(reinterpret_cast<char*>(all_py[f].data()), sizeof(double) * N);
        in.read(reinterpret_cast<char*>(all_ux[f].data()), sizeof(double) * N);
        in.read(reinterpret_cast<char*>(all_uy[f].data()), sizeof(double) * N);
        in.read(reinterpret_cast<char*>(all_vx[f].data()), sizeof(double) * N);
        in.read(reinterpret_cast<char*>(all_vy[f].data()), sizeof(double) * N);
    }

    // Store per-frame local psi6 (Voronoi) for time autocorrelation C6(t)
    std::vector<std::vector<double>> psi6_re(F, std::vector<double>(N));
    std::vector<std::vector<double>> psi6_im(F, std::vector<double>(N));
    std::vector<double> gP6_re(F), gP6_im(F);

    // Spatial correlation bins (r in units of a0, up to 0.5*min(Lx,Ly))
    double rmax = 0.5 * std::min(Lx, Ly);
    double dr = 0.25 * a0;
    int nbins = std::max(10, static_cast<int>(rmax / dr));
    std::vector<double> g6_num(nbins, 0.0), gG_num(nbins, 0.0), g_cnt(nbins, 0.0);

    // Sub-block scaling (Kapfer-Krauth / Bagchi-Andersen-Swope): Msub = 1, 2, 3, 4, 6, 8
    int sub_divs[6] = {1, 2, 3, 4, 6, 8};
    double sub_P6_sq[6] = {0, 0, 0, 0, 0, 0};
    double sub_cnt[6] = {0, 0, 0, 0, 0, 0};

    // Scalar observables
    double sum_vrms = 0.0, sum_v2 = 0.0;
    double sum_abs_psi6 = 0.0, sum_psi6_sq = 0.0;
    double sum_gP6 = 0.0, sum_gP6_2 = 0.0, sum_gP6_4 = 0.0;
    double sum_fdef = 0.0, sum_f5 = 0.0, sum_f7 = 0.0, sum_f_free_disc = 0.0, sum_f_57pair = 0.0;
    double sum_rho_var = 0.0;

    // Local density histogram (in units of mean phi, range [0.5, 1.5], 40 bins)
    int hbins = 40;
    std::vector<double> hist_phi(hbins, 0.0), hist_p6(hbins, 0.0);

    std::vector<VorCell> cells;
    double G0_mag = 4.0 * PI / (std::sqrt(3.0) * a0);

    // Sample spatial g6/gG on up to 60 evenly spaced frames to keep runtime < 0.5s
    int sp_stride = std::max(1, F / 20);
    int sp_frames = 0;

    for (int f = 0; f < F; ++f) {
        compute_voronoi(N, Lx, Ly, all_px[f].data(), all_py[f].data(), cells);

        double vr2 = 0.0;
        double gr = 0.0, gi = 0.0;
        int n5 = 0, n7 = 0, ndef = 0, n_free_disc = 0, n_57pair = 0;
        double mean_loc_phi = 0.0, mean_loc_phi2 = 0.0;

        for (int i = 0; i < N; ++i) {
            vr2 += all_vx[f][i] * all_vx[f][i] + all_vy[f][i] * all_vy[f][i];
            double pr = cells[i].psi6_re, pi_v = cells[i].psi6_im;
            psi6_re[f][i] = pr;
            psi6_im[f][i] = pi_v;
            double pabs = std::hypot(pr, pi_v);
            sum_abs_psi6 += pabs;
            sum_psi6_sq += pr * pr + pi_v * pi_v;
            gr += pr; gi += pi_v;

            int z = cells[i].coord;
            if (z != 6) ++ndef;
            if (z == 5) ++n5;
            if (z == 7) ++n7;

            // Local Voronoi density
            double loc_phi = (cells[i].area > 1e-12) ? (PI / cells[i].area) : phi;
            mean_loc_phi += loc_phi;
            mean_loc_phi2 += loc_phi * loc_phi;
            int bp = static_cast<int>((loc_phi / phi - 0.5) / 1.0 * hbins);
            if (bp >= 0 && bp < hbins) hist_phi[bp] += 1.0;
            int b6 = static_cast<int>(pabs * hbins);
            if (b6 >= hbins) b6 = hbins - 1;
            if (b6 >= 0) hist_p6[b6] += 1.0;
        }
        // Defect topology: count isolated disclinations (z!=6 with NO z!=6 Voronoi neighbor)
        // and isolated 5-7 dislocation pairs (5-fold with exactly one 7-fold defect neighbor, whose only defect neighbor is that 5-fold)
        for (int i = 0; i < N; ++i) {
            int zi = cells[i].coord;
            if (zi == 6) continue;
            int def_nbrs = 0, def_j = -1;
            for (int j : cells[i].nbrs) {
                if (cells[j].coord != 6) { ++def_nbrs; def_j = j; }
            }
            if (def_nbrs == 0) ++n_free_disc;
            else if (def_nbrs == 1 && zi == 5 && cells[def_j].coord == 7) {
                int back_def = 0;
                for (int k : cells[def_j].nbrs) if (cells[k].coord != 6) ++back_def;
                if (back_def == 1) ++n_57pair;
            }
        }

        double vrms_f = std::sqrt(vr2 / N);
        sum_vrms += vrms_f;
        sum_v2 += vr2 / N;

        gr /= N; gi /= N;
        gP6_re[f] = gr; gP6_im[f] = gi;
        double gp2 = gr * gr + gi * gi;
        double gp = std::sqrt(gp2);
        sum_gP6 += gp;
        sum_gP6_2 += gp2;
        sum_gP6_4 += gp2 * gp2;
        sum_fdef += static_cast<double>(ndef) / N;
        sum_f5 += static_cast<double>(n5) / N;
        sum_f7 += static_cast<double>(n7) / N;
        sum_f_free_disc += static_cast<double>(n_free_disc) / N;
        sum_f_57pair += static_cast<double>(2 * n_57pair) / N;
        mean_loc_phi /= N; mean_loc_phi2 /= N;
        sum_rho_var += (mean_loc_phi2 - mean_loc_phi * mean_loc_phi) / (phi * phi);

        // Sub-block <|Psi6(L_B)|^2>
        for (int s = 0; s < 6; ++s) {
            int M = sub_divs[s];
            std::vector<double> bre(M * M, 0.0), bim(M * M, 0.0);
            std::vector<int> bcnt(M * M, 0);
            for (int i = 0; i < N; ++i) {
                int bx = std::min(M - 1, std::max(0, static_cast<int>(all_px[f][i] / Lx * M)));
                int by = std::min(M - 1, std::max(0, static_cast<int>(all_py[f][i] / Ly * M)));
                int bi = by * M + bx;
                bre[bi] += psi6_re[f][i];
                bim[bi] += psi6_im[f][i];
                bcnt[bi] += 1;
            }
            for (int bi = 0; bi < M * M; ++bi) {
                if (bcnt[bi] > 0) {
                    double r = bre[bi] / bcnt[bi], im = bim[bi] / bcnt[bi];
                    sub_P6_sq[s] += r * r + im * im;
                    sub_cnt[s] += 1.0;
                }
            }
        }

        // Spatial g6(r) and gG(r)
        if (f % sp_stride == 0) {
            ++sp_frames;
            // Choose reciprocal lattice vector G0 aligned with global Psi6 orientation theta0
            double theta0 = std::atan2(gi, gr) / 6.0;
            // Six Bragg directions (average over the 3 independent reciprocal lattice directions!)
            double gx[3], gy[3];
            for (int d = 0; d < 3; ++d) {
                double ang = theta0 + PI / 6.0 + d * PI / 3.0;
                gx[d] = G0_mag * std::cos(ang);
                gy[d] = G0_mag * std::sin(ang);
            }
            for (int i = 0; i < N; ++i) {
                double xi = all_px[f][i], yi = all_py[f][i];
                double p6ri = psi6_re[f][i], p6ii = psi6_im[f][i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = all_px[f][j] - xi;
                    double dy = all_py[f][j] - yi;
                    if (dx > 0.5 * Lx) dx -= Lx;
                    if (dx < -0.5 * Lx) dx += Lx;
                    if (dy > 0.5 * Ly) dy -= Ly;
                    if (dy < -0.5 * Ly) dy += Ly;
                    double r = std::hypot(dx, dy);
                    int b = static_cast<int>(r / dr);
                    if (b >= 0 && b < nbins) {
                        g6_num[b] += p6ri * psi6_re[f][j] + p6ii * psi6_im[f][j];
                        double cg = (std::cos(gx[0]*dx + gy[0]*dy) +
                                     std::cos(gx[1]*dx + gy[1]*dy) +
                                     std::cos(gx[2]*dx + gy[2]*dy)) / 3.0;
                        gG_num[b] += cg;
                        g_cnt[b] += 1.0;
                    }
                }
            }
        }
    }

    // Time autocorrelations: C6(dt), C6_glob(dt), Cv(dt), MSD(dt)
    int max_lag = std::min(F - 1, F / 2 + 1);
    std::vector<double> C6_t(max_lag + 1, 0.0), C6g_t(max_lag + 1, 0.0);
    std::vector<double> Cv_t(max_lag + 1, 0.0), MSD_t(max_lag + 1, 0.0);
    double norm_p6 = sum_psi6_sq / (static_cast<double>(F) * N);
    double norm_P6 = sum_gP6_2 / F;
    double norm_v2 = sum_v2 / F;

    for (int lag = 0; lag <= max_lag; ++lag) {
        double s6 = 0.0, sg6 = 0.0, sv = 0.0, smsd = 0.0;
        int cnt = F - lag;
        for (int t0 = 0; t0 < cnt; ++t0) {
            int t1 = t0 + lag;
            sg6 += gP6_re[t0] * gP6_re[t1] + gP6_im[t0] * gP6_im[t1];
            for (int i = 0; i < N; ++i) {
                s6 += psi6_re[t0][i] * psi6_re[t1][i] + psi6_im[t0][i] * psi6_im[t1][i];
                sv += all_vx[t0][i] * all_vx[t1][i] + all_vy[t0][i] * all_vy[t1][i];
                double dx = all_ux[t1][i] - all_ux[t0][i];
                double dy = all_uy[t1][i] - all_uy[t0][i];
                smsd += dx * dx + dy * dy;
            }
        }
        C6_t[lag] = (norm_p6 > 1e-15) ? (s6 / (static_cast<double>(cnt) * N * norm_p6)) : 0.0;
        C6g_t[lag] = (norm_P6 > 1e-15) ? (sg6 / (cnt * norm_P6)) : 0.0;
        Cv_t[lag] = (norm_v2 > 1e-15) ? (sv / (static_cast<double>(cnt) * N * norm_v2)) : 0.0;
        MSD_t[lag] = smsd / (static_cast<double>(cnt) * N);
    }

    // Estimate tau6 (1/e crossing or integral if decayed) and Deff from MSD late slope
    double tau6_e = -1.0;
    for (int lag = 1; lag <= max_lag; ++lag) {
        if (C6_t[lag] <= std::exp(-1.0)) {
            double f0 = C6_t[lag - 1], f1 = C6_t[lag];
            double frac = (f0 - std::exp(-1.0)) / std::max(1e-12, f0 - f1);
            tau6_e = ((lag - 1) + frac) * dt_snap;
            break;
        }
    }
    double C6_end = C6_t[max_lag];

    // Effective diffusivity D_eff = (MSD(t2) - MSD(t1)) / (4*(t2-t1)) over second half of lags
    int l1 = std::max(1, max_lag / 3), l2 = max_lag;
    double D_eff = (l2 > l1) ? (MSD_t[l2] - MSD_t[l1]) / (4.0 * (l2 - l1) * dt_snap) : 0.0;

    // Fit sub-block exponent eta6_sub from M=2,3,4,6 (avoiding M=1 box-wide and M=8 too tiny)
    // <|Psi6(L_B)|^2> ~ L_B^(-eta6) => slope of log(<|Psi6|^2>) vs log(1/M) is +eta6?
    // Wait: L_B = L/M, so log(L_B) = log(L) - log(M). <|Psi6|^2> ~ L_B^(-eta) ~ M^(+eta)!
    // So slope of log(<|Psi6|^2>) vs log(M) = +eta6!
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int nf = 0;
    for (int s = 1; s <= 4; ++s) { // M = 2, 3, 4, 6 (only if avg particles per subblock >= 6)
        if (N / (sub_divs[s] * sub_divs[s]) < 6) continue;
        double lx = std::log(static_cast<double>(sub_divs[s]));
        double ly = std::log(std::max(1e-15, sub_P6_sq[s] / sub_cnt[s]));
        sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; ++nf;
    }
    double eta6_sub = (nf >= 2) ? (nf * sxy - sx * sy) / (nf * sxx - sx * sx) : -1.0;

    // Fit spatial g6(r) power-law exponent eta6_sp over r in [2*a0, min(0.45*L, 8*a0)]
    double gsx = 0, gsy = 0, gsxx = 0, gsxy = 0; int gnf = 0;
    for (int b = 0; b < nbins; ++b) {
        if (g_cnt[b] < 50) continue;
        double r = (b + 0.5) * dr;
        double g6v = g6_num[b] / g_cnt[b];
        if (r >= 1.8 * a0 && r <= 0.42 * std::min(Lx, Ly) && g6v > 0.01) {
            double lx = std::log(r / a0);
            double ly = std::log(g6v);
            gsx += lx; gsy += ly; gsxx += lx * lx; gsxy += lx * ly; ++gnf;
        }
    }
    double eta6_sp = (gnf >= 3) ? -(gnf * gsxy - gsx * gsy) / (gnf * gsxx - gsx * gsx) : -1.0;

    double mean_vrms = sum_vrms / F;
    double mean_p6 = sum_abs_psi6 / (static_cast<double>(F) * N);
    double mean_P6 = sum_gP6 / F;
    double mean_P6_2 = sum_gP6_2 / F;
    double mean_P6_4 = sum_gP6_4 / F;
    double chi6 = N * (mean_P6_2 - mean_P6 * mean_P6);
    double U4 = (mean_P6_2 > 1e-15) ? (1.0 - mean_P6_4 / (3.0 * mean_P6_2 * mean_P6_2)) : 0.0;

    std::printf("SUMMARY file=%s N=%d F=%d phi=%.4f vrms=%.5f Deff=%.5f mp6=%.4f gP6=%.4f chi6=%.3f U4=%.4f fdef=%.4f fdisc=%.4f f57=%.4f rho_var=%.4f eta6_sub=%.3f eta6_sp=%.3f tau6_e=%.2f C6_end=%.4f\n",
                fname.c_str(), N, F, phi, mean_vrms, D_eff, mean_p6, mean_P6, chi6, U4,
                sum_fdef / F, sum_f_free_disc / F, sum_f_57pair / F, sum_rho_var / F,
                eta6_sub, eta6_sp, tau6_e, C6_end);

    if (!out_prefix.empty()) {
        std::ofstream fg(out_prefix + "_spatial.csv");
        fg << "r_over_a0,g6,g6_norm,gG,count\n";
        for (int b = 0; b < nbins; ++b) {
            if (g_cnt[b] > 0) {
                double r = (b + 0.5) * dr;
                double g6v = g6_num[b] / g_cnt[b];
                fg << (r / a0) << "," << g6v << "," << (norm_p6 > 0 ? g6v / norm_p6 : 0.0)
                   << "," << (gG_num[b] / g_cnt[b]) << "," << g_cnt[b] << "\n";
            }
        }
        std::ofstream ft(out_prefix + "_time.csv");
        ft << "t,C6,C6_glob,Cv,MSD\n";
        for (int lag = 0; lag <= max_lag; ++lag) {
            ft << (lag * dt_snap) << "," << C6_t[lag] << "," << C6g_t[lag]
               << "," << Cv_t[lag] << "," << MSD_t[lag] << "\n";
        }
        std::ofstream fs(out_prefix + "_subblock.csv");
        fs << "M_div,L_B_over_a0,Psi6_sq\n";
        for (int s = 0; s < 6; ++s) {
            if (sub_cnt[s] > 0) {
                fs << sub_divs[s] << "," << (std::sqrt(Lx * Ly) / (sub_divs[s] * a0))
                   << "," << (sub_P6_sq[s] / sub_cnt[s]) << "\n";
            }
        }
        std::ofstream fh(out_prefix + "_hist.csv");
        fh << "bin_center_phi_ratio,p_phi,bin_center_p6,p_p6\n";
        double tot_h = static_cast<double>(F) * N;
        for (int b = 0; b < hbins; ++b) {
            fh << (0.5 + (b + 0.5) / hbins) << "," << (hist_phi[b] / tot_h)
               << "," << ((b + 0.5) / hbins) << "," << (hist_p6[b] / tot_h) << "\n";
        }
    }
    return 0;
}
