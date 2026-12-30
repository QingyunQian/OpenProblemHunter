// kpm_eval.cpp — Ultra-fast exact Jackson-kernel KPM spectrum & discrete-box Debye evaluator
// Reads <prefix>_summary.csv and <prefix>_kpm.bin, evaluates per-sample D(omega), continuum D_D(omega),
// exact discrete periodic-box Debye D_D^{(L)}(omega) (convolved with exact KPM Jackson kernel width),
// and outputs <prefix>_spec.csv (mean + SE) and <prefix>_samples_spec.bin (for sample-level bootstrap!).

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct SummaryRow {
    int sample;
    int N_active;
    double E_IS, pressure, mean_z, G_aff, G_tot, ML_aff, ML_tot, K_tot, cT, cL, omega_D, A_D, lam_max;
};

std::vector<SummaryRow> load_summary(const std::string& path) {
    std::vector<SummaryRow> rows;
    std::ifstream f(path);
    std::string line;
    std::getline(f, line); // header
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string tok;
        std::vector<double> v;
        while (std::getline(ss, tok, ',')) v.push_back(std::stod(tok));
        if (v.size() < 15) continue;
        SummaryRow r{};
        r.sample = (int)v[0]; r.N_active = (int)v[1];
        r.E_IS = v[2]; r.pressure = v[3]; r.mean_z = v[4];
        r.G_aff = v[5]; r.G_tot = v[6]; r.ML_aff = v[7]; r.ML_tot = v[8]; r.K_tot = v[9];
        r.cT = v[10]; r.cL = v[11]; r.omega_D = v[12]; r.A_D = v[13]; r.lam_max = v[14];
        rows.push_back(r);
    }
    return rows;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: kpm_eval <prefix> [rho=1.0] [n_pts=800] [M_use=0]\n";
        return 1;
    }
    std::string prefix = argv[1];
    double rho = (argc >= 3) ? std::stod(argv[2]) : 1.0;
    int n_pts = (argc >= 4) ? std::stoi(argv[3]) : 800;
    int M_use = (argc >= 5) ? std::stoi(argv[4]) : 0;

    auto rows = load_summary(prefix + "_summary.csv");
    int S = (int)rows.size();
    if (S == 0) { std::cerr << "Empty summary: " << prefix << "\n"; return 1; }

    std::ifstream fm(prefix + "_kpm.bin", std::ios::binary);
    int n_samples = 0, M = 0;
    fm.read((char*)&n_samples, sizeof(int));
    fm.read((char*)&M, sizeof(int));
    std::vector<double> lam_max(n_samples);
    fm.read((char*)lam_max.data(), n_samples * sizeof(double));
    std::vector<double> mu((size_t)n_samples * M);
    fm.read((char*)mu.data(), (size_t)n_samples * M * sizeof(double));
    fm.close();

    if (M_use <= 0 || M_use > M) M_use = M;

    // Jackson kernel weights for M_use moments
    std::vector<double> g(M_use);
    double a = PI / (M_use + 1.0);
    double cot_a = 1.0 / std::tan(a);
    for (int m = 0; m < M_use; ++m) {
        g[m] = ((M_use - m + 1.0) * std::cos(a * m) + std::sin(a * m) * cot_a) / (M_use + 1.0);
    }

    double w_max_all = 0.0;
    for (int s = 0; s < n_samples; ++s) w_max_all = std::max(w_max_all, std::sqrt(lam_max[s]));
    double w_hi = 0.96 * w_max_all;
    double w_lo = 0.002 * w_max_all;
    // Hybrid grid: 200 log-spaced points in [w_lo, 0.25*w_hi] + (n_pts-200) linear points up to w_hi
    int n_log = std::min(220, n_pts / 3);
    int n_lin = n_pts - n_log;
    double w_mid = 0.25 * w_hi;
    std::vector<double> omegas;
    omegas.reserve(n_pts);
    for (int i = 0; i < n_log; ++i) {
        double t = (double)i / n_log;
        omegas.push_back(w_lo * std::pow(w_mid / w_lo, t));
    }
    for (int i = 0; i < n_lin; ++i) {
        double t = (double)i / (n_lin - 1);
        omegas.push_back(w_mid + t * (w_hi - w_mid));
    }

    // Precompute discrete 3D periodic-box k-shell multiplicities for n^2 = 1 .. 600
    const int n2_max = 600;
    std::vector<int> mult(n2_max + 1, 0);
    int nmax = (int)std::sqrt((double)n2_max);
    for (int nx = -nmax; nx <= nmax; ++nx) {
        for (int ny = -nmax; ny <= nmax; ++ny) {
            for (int nz = -nmax; nz <= nmax; ++nz) {
                int n2 = nx*nx + ny*ny + nz*nz;
                if (n2 >= 1 && n2 <= n2_max) mult[n2]++;
            }
        }
    }

    std::vector<double> D_tot_all((size_t)n_samples * n_pts, 0.0);
    std::vector<double> D_cont_all((size_t)n_samples * n_pts, 0.0);
    std::vector<double> D_disc_all((size_t)n_samples * n_pts, 0.0);

    for (int s = 0; s < n_samples; ++s) {
        double lmax = lam_max[s];
        const double* mus = &mu[(size_t)s * M];
        std::vector<double> c(M_use);
        for (int m = 0; m < M_use; ++m) c[m] = g[m] * mus[m];

        // Effective KPM frequency width sigma_w ~ pi * sqrt(lmax) / (2 * sqrt(3) * M_use)
        double sig_kpm = PI * std::sqrt(lmax) / (2.0 * std::sqrt(3.0) * M_use);
        double cT = rows[s].cT, cL = rows[s].cL, A_D = rows[s].A_D;
        double rho_eff = (rows[s].omega_D * rows[s].omega_D * rows[s].omega_D)
                       * (2.0 / (cT*cT*cT) + 1.0 / (cL*cL*cL)) / (18.0 * PI * PI);
        double L_box = std::cbrt((double)rows[s].N_active / std::max(1e-12, rho_eff));
        double k1 = 2.0 * PI / L_box;
        double inv_dof = 1.0 / (3.0 * rows[s].N_active - 3.0);
        double w_disc_cut = cT * k1 * std::sqrt((double)n2_max) * 0.92;

        for (int i = 0; i < n_pts; ++i) {
            double w = omegas[i];
            double w2 = w * w;
            if (w2 < lmax * (1.0 - 1e-9)) {
                double x = 2.0 * w2 / lmax - 1.0;
                double b1 = 0.0, b2 = 0.0;
                for (int m = M_use - 1; m >= 1; --m) {
                    double b0 = 2.0 * x * b1 - b2 + 2.0 * c[m];
                    b2 = b1; b1 = b0;
                }
                double Sval = c[0] + x * b1 - b2;
                D_tot_all[(size_t)s * n_pts + i] = (2.0 / (PI * std::sqrt(lmax - w2))) * Sval;
            }
            D_cont_all[(size_t)s * n_pts + i] = A_D * w2;
            // Exact discrete periodic-box Debye spectrum broadened by exact KPM Gaussian width sig_kpm
            // (matches continuum A_D * w^2 seamlessly above w_disc_cut)
            if (w < w_disc_cut) {
                double dd = 0.0;
                double inv_2s2 = 1.0 / (2.0 * sig_kpm * sig_kpm);
                double norm_g = 1.0 / (std::sqrt(2.0 * PI) * sig_kpm);
                for (int n2 = 1; n2 <= n2_max; ++n2) {
                    int mlt = mult[n2];
                    if (mlt == 0) continue;
                    double k = k1 * std::sqrt((double)n2);
                    double wT = cT * k;
                    if (std::abs(w - wT) < 5.0 * sig_kpm) {
                        dd += 2.0 * mlt * norm_g * std::exp(-(w - wT)*(w - wT) * inv_2s2);
                    }
                    double wL = cL * k;
                    if (std::abs(w - wL) < 5.0 * sig_kpm) {
                        dd += 1.0 * mlt * norm_g * std::exp(-(w - wL)*(w - wL) * inv_2s2);
                    }
                }
                D_disc_all[(size_t)s * n_pts + i] = dd * inv_dof;
            } else {
                D_disc_all[(size_t)s * n_pts + i] = A_D * w2;
            }
        }
    }

    // Write summary spectrum CSV
    std::ofstream fo(prefix + "_spec.csv");
    fo << std::setprecision(10) << "omega,D_tot,D_tot_se,D_cont,D_disc,DG_cont,DG_cont_se,DG_disc,DG_disc_se\n";
    for (int i = 0; i < n_pts; ++i) {
        double mt = 0, mc = 0, md = 0, mgc = 0, mgd = 0;
        for (int s = 0; s < n_samples; ++s) {
            double dt = D_tot_all[(size_t)s * n_pts + i];
            double dc = D_cont_all[(size_t)s * n_pts + i];
            double dd = D_disc_all[(size_t)s * n_pts + i];
            mt += dt; mc += dc; md += dd; mgc += (dt - dc); mgd += (dt - dd);
        }
        mt /= n_samples; mc /= n_samples; md /= n_samples; mgc /= n_samples; mgd /= n_samples;
        double vt = 0, vgc = 0, vgd = 0;
        for (int s = 0; s < n_samples; ++s) {
            double dt = D_tot_all[(size_t)s * n_pts + i];
            double dc = D_cont_all[(size_t)s * n_pts + i];
            double dd = D_disc_all[(size_t)s * n_pts + i];
            vt  += (dt - mt) * (dt - mt);
            vgc += ((dt - dc) - mgc) * ((dt - dc) - mgc);
            vgd += ((dt - dd) - mgd) * ((dt - dd) - mgd);
        }
        double fac = (n_samples > 1) ? 1.0 / (n_samples * (n_samples - 1.0)) : 0.0;
        fo << omegas[i] << "," << mt << "," << std::sqrt(vt * fac) << ","
           << mc << "," << md << ","
           << mgc << "," << std::sqrt(vgc * fac) << ","
           << mgd << "," << std::sqrt(vgd * fac) << "\n";
    }
    fo.close();

    // Also write per-sample spectra binary for exact sample-level bootstrap!
    std::ofstream fb(prefix + "_samples_spec.bin", std::ios::binary);
    fb.write((char*)&n_samples, sizeof(int));
    fb.write((char*)&n_pts, sizeof(int));
    fb.write((char*)omegas.data(), n_pts * sizeof(double));
    fb.write((char*)D_tot_all.data(), D_tot_all.size() * sizeof(double));
    fb.write((char*)D_cont_all.data(), D_cont_all.size() * sizeof(double));
    fb.write((char*)D_disc_all.data(), D_disc_all.size() * sizeof(double));
    fb.close();
    return 0;
}
