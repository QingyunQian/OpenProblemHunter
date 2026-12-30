// 2D Overdamped Brownian Shape-Motion (Metropolis Random Walk) Engine
// Implements Randrup & Moller (PRL 106, 132503 (2011); PRC 88, 064606 (2013);
// Mumpower, Jaffke, Verriere & Randrup, PRC 101, 054607 (2020)):
// strongly damped Smoluchowski shape evolution on a macroscopic-microscopic
// potential-energy surface U_E(q, alpha) = U_macro + S(E*) * U_micro.
//
// Build: g++ -O3 -std=c++17 -fopenmp -o bsm_2d bsm_2d.cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: bsm_2d <pes_input.txt> <yield_output.txt> [n_walks=50000] [seed=202601]\n";
        return 1;
    }
    std::string in_path = argv[1];
    std::string out_path = argv[2];
    int n_walks = (argc >= 4) ? std::stoi(argv[3]) : 50000;
    uint64_t base_seed = (argc >= 5) ? std::stoull(argv[4]) : 202601ULL;

    std::ifstream fin(in_path);
    if (!fin) {
        std::cerr << "Cannot open input PES file: " << in_path << "\n";
        return 1;
    }

    int n_cases = 0;
    fin >> n_cases;
    std::ofstream fout(out_path);
    fout << std::setprecision(10);
    fout << n_cases << "\n";

    for (int c = 0; c < n_cases; ++c) {
        int Zp, Ap, Nq, Na;
        double E_tot, E_damp, a_A, E_tilt, q_sa_idx;
        fin >> Zp >> Ap >> Nq >> Na >> E_tot >> E_damp >> a_A >> E_tilt >> q_sa_idx;

        std::vector<int> A_vals(Na);
        for (int j = 0; j < Na; ++j) fin >> A_vals[j];

        std::vector<double> U_mac(Nq * Na), U_mic(Nq * Na);
        for (int i = 0; i < Nq; ++i)
            for (int j = 0; j < Na; ++j)
                fin >> U_mac[i * Na + j];
        for (int i = 0; i < Nq; ++i)
            for (int j = 0; j < Na; ++j)
                fin >> U_mic[i * Na + j];

        // Self-consistent effective PES U_E(q, alpha) and local nuclear temperature T(q, alpha):
        //   U_E = U_mac + exp(-max(E_tot - U_E, 0) / E_damp) * U_mic
        //   T   = sqrt(max(E_tot - U_E, 0) / a_A + T_floor^2)
        // Smooth quadratic bias potential acts strictly for i < q_sa_idx and vanishes identically
        // for i >= q_sa_idx (Mumpower et al. 2020 Eq. 27).
        std::vector<double> U_eff(Nq * Na), T_loc(Nq * Na);
        const double T_floor = 0.35;
        for (int i = 0; i < Nq; ++i) {
            double bias = 0.0;
            if (i < q_sa_idx && q_sa_idx > 0.0) {
                double frac = (q_sa_idx - i) / q_sa_idx;
                bias = E_tilt * frac * frac;
            }
            for (int j = 0; j < Na; ++j) {
                int idx = i * Na + j;
                double umac = U_mac[idx];
                double umic = U_mic[idx];
                double ue = umac + umic;
                for (int it = 0; it < 12; ++it) {
                    double estar = std::max(E_tot - ue, 0.0);
                    double S = std::exp(-estar / E_damp);
                    ue = 0.5 * ue + 0.5 * (umac + S * umic);
                }
                double estar = std::max(E_tot - ue, 0.0);
                ue = umac + std::exp(-estar / E_damp) * umic;
                U_eff[idx] = ue + bias;
                double T_fg = std::sqrt(std::max(E_tot - ue, 0.0) / a_A);
                T_loc[idx] = std::sqrt(T_fg * T_fg + T_floor * T_floor);
            }
        }

        int j_sym = 0;
        double best_d = 1e9;
        for (int j = 0; j < Na; ++j) {
            double d = std::abs(A_vals[j] - 0.5 * Ap);
            if (d < best_d) { best_d = d; j_sym = j; }
        }
        const int i_start = 1;
        const int max_steps = 25000;
        static const int di[8] = {-1, -1, -1,  0, 0,  1, 1, 1};
        static const int dj[8] = {-1,  0,  1, -1, 1, -1, 0, 1};

        std::vector<long long> counts(Na, 0);
        long long total_sciss = 0;
        long long total_steps_acc = 0;

        #pragma omp parallel
        {
#ifdef _OPENMP
            int tid = omp_get_thread_num();
#else
            int tid = 0;
#endif
            std::mt19937_64 rng(base_seed + 1000003ULL * (uint64_t)c + 7919ULL * (uint64_t)tid);
            std::uniform_int_distribution<int> move_dist(0, 7);
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            std::vector<long long> local_counts(Na, 0);
            long long local_sciss = 0;
            long long local_steps = 0;

            #pragma omp for schedule(dynamic, 512)
            for (int w = 0; w < n_walks; ++w) {
                int qi = i_start;
                int aj = j_sym;
                for (int step = 0; step < max_steps; ++step) {
                    int m = move_dist(rng);
                    int nq = qi + di[m];
                    int na = aj + dj[m];
                    if (nq < 0 || nq >= Nq || na < 0 || na >= Na) continue;
                    double dU = U_eff[nq * Na + na] - U_eff[qi * Na + aj];
                    if (dU <= 0.0 || u01(rng) < std::exp(-dU / T_loc[qi * Na + aj])) {
                        qi = nq;
                        aj = na;
                    }
                    if (qi == Nq - 1) {
                        local_counts[aj]++;
                        local_sciss++;
                        local_steps += step + 1;
                        break;
                    }
                }
            }

            #pragma omp critical
            {
                for (int j = 0; j < Na; ++j) counts[j] += local_counts[j];
                total_sciss += local_sciss;
                total_steps_acc += local_steps;
            }
        }

        // Exact mirror symmetrization: A_vals is strictly symmetric around Ap/2, so index (Na - 1 - j)
        // is the exact complementary partner Ap - A_vals[j].
        std::vector<double> Y(Na, 0.0);
        if (total_sciss > 0) {
            for (int j = 0; j < Na; ++j) {
                double p = (double)counts[j] / (double)total_sciss;
                Y[j] += p;
                Y[(Na - 1) - j] += p;
            }
            double s = 0.0;
            for (double v : Y) s += v;
            if (s > 0.0) for (double& v : Y) v *= 2.0 / s;
        }

        fout << Zp << " " << Ap << " " << total_sciss << " "
             << (total_sciss > 0 ? (double)total_steps_acc / total_sciss : 0.0) << "\n";
        for (int j = 0; j < Na; ++j) {
            fout << A_vals[j] << " " << Y[j] << (j + 1 == Na ? "\n" : " ");
        }
    }
    return 0;
}
