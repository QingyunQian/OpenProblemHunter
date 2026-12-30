// =============================================================================
// Validation of 4c DCB+QED+CI+sMBPT2 against Official NIST ASD (IP1 - IP6)
// across Period 6/7/8 candidate homologues (La, Ce, Hf, Tl, Pb, Ac, Th, U, E120, E121)
// =============================================================================
#define main dcb_unit_main_unused
#include "dcb_qed_atom.cpp"
#undef main

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace dcb;

struct IonState {
    int q, core_Z;
    std::vector<SubshellSpec> val;
};

struct ValElement {
    std::string sym;
    int Z, A, period;
    int n_cf_orbs;  // correlates ALL pairs among outer (P-1)s,(P-1)p + valence (continuous across core closure!)
    std::vector<IonState> states;
    std::vector<double> nist_ips;
};

std::vector<SubshellSpec> make_cfg(int core_Z, const std::vector<SubshellSpec>& val) {
    auto c = noble_core(core_Z);
    for (auto s : val) if (s.q > 0) c.push_back(s);
    return c;
}

int main() {
    if (!std::getenv("OMP_NUM_THREADS")) omp_set_num_threads(8);
    // Uniform outer-core-sp + valence correlation space (NO discontinuity at noble-gas core closure!):
    //   Period 6 (La, Ce):   5s, 5p1/2, 5p3/2 (idx 14..16) + valence
    //   Period 6 (Hf):       5s, 5p1/2, 5p3/2 (idx 14..16) + 4f14? skip 4f -> correlate 5d, 6s (idx 19+) + 5p
    //   Period 6 (Tl, Pb):   5d3/2, 5d5/2 (idx 19..20) + 6s, 6p
    //   Period 7 (Ac,Th,U):  6s, 6p1/2, 6p3/2 (idx 21..23) + valence
    //   Period 8 (E120,E121):7s, 7p1/2, 7p3/2 (idx 28..30) + valence
    std::vector<ValElement> elems = {
        {"La", 57, 139, 6, 14, {
            {0, 54, {{5,+2,1},{6,-1,2}}},
            {1, 54, {{5,+2,2}}},
            {2, 54, {{5,+2,1}}},
            {3, 54, {}},
            {4, 36, {{4,+2,4},{4,-3,6},{5,-1,2},{5,+1,2},{5,-2,3}}},
        }, {5.5769, 11.185, 19.177, 49.95}},

        {"Ce", 58, 140, 6, 14, {
            {0, 54, {{4,+3,1},{5,+2,1},{6,-1,2}}},
            {1, 54, {{4,+3,1},{5,+2,2}}},
            {2, 54, {{4,+3,2}}},
            {3, 54, {{4,+3,1}}},
            {4, 54, {}},
            {5, 36, {{4,+2,4},{4,-3,6},{5,-1,2},{5,+1,2},{5,-2,3}}},
        }, {5.5386, 10.956, 20.197, 36.906, 65.55}},

        {"Tl", 81, 205, 6, 19, {
            {0, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,1}}},
            {1, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2}}},
            {2, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,1}}},
            {3, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6}}},
            {4, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,5}}},
        }, {6.1083, 20.428, 29.852, 51.14}},

        {"Pb", 82, 208, 6, 19, {
            {0, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,2}}},
            {1, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,1}}},
            {2, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2}}},
            {3, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,1}}},
            {4, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6}}},
        }, {7.4167, 15.032, 31.937, 42.333}},

        {"Ac", 89, 227, 7, 21, {
            {0, 86, {{6,+2,1},{7,-1,2}}},
            {1, 86, {{7,-1,2}}},
            {2, 86, {{7,-1,1}}},
            {3, 86, {}},
            {4, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,2},{6,-2,3}}},
        }, {5.3802, 11.75, 17.436, 44.8}},

        {"Th", 90, 232, 7, 21, {
            {0, 86, {{6,+2,2},{7,-1,2}}},
            {1, 86, {{6,+2,1},{7,-1,2}}},
            {2, 86, {{5,+3,1},{6,+2,1}}},
            {3, 86, {{5,+3,1}}},
            {4, 86, {}},
            {5, 54, {{4,+3,6},{4,-4,8},{5,+2,4},{5,-3,6},{6,-1,2},{6,+1,2},{6,-2,3}}},
        }, {6.3067, 12.10, 18.32, 28.648, 58.0}},

        {"U",  92, 238, 7, 21, {
            {0, 86, {{5,+3,3},{6,+2,1},{7,-1,2}}},
            {1, 86, {{5,+3,3},{7,-1,2}}},
            {2, 86, {{5,+3,4}}},
            {3, 86, {{5,+3,3}}},
            {4, 86, {{5,+3,2}}},
            {5, 86, {{5,+3,1}}},
            {6, 86, {}},
        }, {6.1941, 11.6, 19.8, 36.7, 46.0, 62.0}},

        {"E120", 120, 300, 8, 28, {
            {0, 118, {{8,-1,2}}},
            {1, 118, {{8,-1,1}}},
            {2, 118, {}},
        }, {5.851, 11.4}},

        {"E121", 121, 305, 8, 28, {
            {0, 118, {{8,-1,2},{8,+1,1}}},
            {1, 118, {{8,-1,2}}},
            {2, 118, {{8,-1,1}}},
            {3, 118, {}},
        }, {4.447, 11.6, 18.2}},
    };

    std::cout << "=== 4-COMPONENT DCB+QED+CI+sMBPT2(RPA) vs OFFICIAL NIST ASD BENCHMARK ===" << std::endl;
    std::cout << std::left << std::setw(6) << "Elem" << std::setw(5) << "IPk"
              << std::right << std::setw(9) << "DCBQ+CI" << std::setw(10) << "+sMBPT2"
              << std::setw(9) << "NIST/Ref" << std::setw(9) << "Err(eV)" << std::endl;

    double sum_sq_ci = 0.0, sum_sq_m2 = 0.0;
    int n_nist = 0;
    for (const auto& el : elems) {
        RelativisticAtomSolver sol;
        sol.init_atom(el.Z, el.A, 5, 50.0, 48, false);
        std::vector<double> E_ci, E_m2;
        for (const auto& st : el.states) {
            auto cfg = make_cfg(st.core_Z, st.val);
            auto r = sol.solve_config(cfg, true);
            double ci = sol.compute_open_shell_multiplet_shift(r);
            // Continuous: correlate ALL pairs >= n_cf_orbs (no discontinuity at closed core!)
            double m2 = sol.compute_mbpt2_energy(r, el.n_cf_orbs, el.n_cf_orbs, el.period, true);
            E_ci.push_back(r.E_DCBQ + ci);
            E_m2.push_back(r.E_DCBQ + ci + m2);
        }
        for (size_t k = 0; k < el.nist_ips.size(); ++k) {
            double ip_ci = (E_ci[k + 1] - E_ci[k]) * HA_TO_EV;
            double ip_m2 = (E_m2[k + 1] - E_m2[k]) * HA_TO_EV;
            double ref = el.nist_ips[k];
            double err = ip_m2 - ref;
            if (el.Z < 100) {
                sum_sq_ci += (ip_ci - ref) * (ip_ci - ref);
                sum_sq_m2 += err * err;
                n_nist++;
            }
            std::cout << std::left << std::setw(6) << el.sym << "IP" << std::setw(3) << (k + 1)
                      << std::right << std::fixed << std::setprecision(3)
                      << std::setw(9) << ip_ci << std::setw(10) << ip_m2
                      << std::setw(9) << ref << std::setw(9) << err << std::endl;
        }
    }
    std::cout << "---------------------------------------------------------" << std::endl;
    std::cout << "NIST ASD RMS error across " << n_nist << " experimental IP1-IP6 transitions:\n"
              << "  Pure 4c DCB+QED+CI        RMS = " << std::sqrt(sum_sq_ci / n_nist) << " eV\n"
              << "  4c DCB+QED+CI+sMBPT2(RPA) RMS = " << std::sqrt(sum_sq_m2 / n_nist) << " eV" << std::endl;
    return 0;
}
