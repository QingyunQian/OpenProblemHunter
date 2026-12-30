// =============================================================================
// Exhaustive 4-Component DCB+QED+CI+sMBPT2 Survey for Period 8 Superheavy Elements
// Target Elements: Z = 121-125, 126 (onset anchor), and Z = 133-134
// Plus Finite-Nuclear-Size Isotope Sensitivity (Delta A = +10/+12)
// =============================================================================
#define main dcb_unit_main_unused
#include "dcb_qed_atom.cpp"
#undef main

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace dcb;

struct CandConfig {
    std::string label;
    int core_Z;
    std::vector<SubshellSpec> val; // outside core_Z
};

struct SolvedCand {
    std::string label;
    double E_DC = 0.0, E_DCB = 0.0, E_DCBQ = 0.0, E_CI = 0.0, E_M2 = 0.0;
    double d_Breit = 0.0, d_QED = 0.0, d_CI = 0.0, d_M2 = 0.0;
    bool has_m2 = false, converged = false;
    double r_outer_core = 0.0; // <r> of outermost core orbital (7p3/2 or 5g/6f)
    std::vector<std::tuple<std::string, int, double, double>> val_orbs; // (label, q, eps_eV, <r>_a0)
};

static std::string orb_name(int n, int kap) {
    static const char LCH[] = "spdfgh";
    int l = kappa_to_l(kap), tj = kappa_to_2j(kap);
    std::ostringstream oss;
    oss << n << LCH[l] << tj << "/2";
    return oss.str();
}

// Helper: build Period 8 configuration from tuple (g7, g9, f5, f7, d3, d5, s8, p1, p3)
CandConfig p8_cfg(int g7, int g9, int f5, int f7, int d3, int d5, int s8, int p1, int p3 = 0) {
    std::vector<SubshellSpec> v;
    std::ostringstream lab;
    auto add = [&](int n, int kap, int q, const char* nm) {
        if (q > 0) {
            v.push_back({n, kap, q});
            if (lab.tellp() > 0) lab << " ";
            lab << nm << "^" << q;
        }
    };
    add(5, +4, g7, "5g7/2");
    add(5, -5, g9, "5g9/2");
    add(6, +3, f5, "6f5/2");
    add(6, -4, f7, "6f7/2");
    add(7, +2, d3, "7d3/2");
    add(7, -3, d5, "7d5/2");
    add(8, -1, s8, "8s");
    add(8, +1, p1, "8p1/2");
    add(8, -2, p3, "8p3/2");
    if (v.empty()) return {"[Og]", 118, {}};
    return {lab.str(), 118, v};
}

// Core-breaking [Og] 7p3/2^{4-h} configuration (for q > Z - 118)
CandConfig p8_core_hole(int holes) {
    std::vector<SubshellSpec> v = {
        {5,+3,6}, {5,-4,8}, {6,+2,4}, {6,-3,6}, {7,-1,2}, {7,+1,2}
    };
    if (4 - holes > 0) v.push_back({7, -2, 4 - holes});
    std::ostringstream lab;
    lab << "[Rn]5f14 6d10 7s2 7p1/2^2 7p3/2^" << (4 - holes);
    return {lab.str(), 86, v};
}

// Enumerate ALL physically relevant competing configurations for Period 8 element Z and charge q
std::vector<CandConfig> get_candidates(int Z, int q) {
    int nv = Z - 118 - q;
    if (nv < 0) return {p8_core_hole(-nv)};
    if (nv == 0) return {p8_cfg(0,0,0,0,0,0,0,0)};

    std::vector<CandConfig> out;
    if (Z == 121) {
        if (q == 0) out = {p8_cfg(0,0,0,0,0,0,2,1), p8_cfg(0,0,0,0,1,0,2,0), p8_cfg(0,0,1,0,0,0,2,0),
                           p8_cfg(1,0,0,0,0,0,2,0), p8_cfg(0,0,0,0,0,0,1,2), p8_cfg(0,0,0,0,1,0,1,1)};
        if (q == 1) out = {p8_cfg(0,0,0,0,0,0,2,0), p8_cfg(0,0,0,0,0,0,1,1), p8_cfg(0,0,0,0,1,0,1,0),
                           p8_cfg(0,0,0,0,0,0,0,2), p8_cfg(0,0,0,0,1,0,0,1), p8_cfg(0,0,0,0,2,0,0,0), p8_cfg(0,0,1,0,0,0,1,0)};
        if (q == 2) out = {p8_cfg(0,0,0,0,0,0,1,0), p8_cfg(0,0,0,0,0,0,0,1), p8_cfg(0,0,0,0,1,0,0,0),
                           p8_cfg(0,0,1,0,0,0,0,0), p8_cfg(1,0,0,0,0,0,0,0)};
    } else if (Z == 122) {
        if (q == 0) out = {p8_cfg(0,0,0,0,1,0,2,1), p8_cfg(0,0,0,0,0,0,2,2), p8_cfg(0,0,0,0,2,0,2,0),
                           p8_cfg(0,0,1,0,0,0,2,1), p8_cfg(0,0,1,0,1,0,2,0), p8_cfg(1,0,0,0,0,0,2,1), p8_cfg(0,0,2,0,0,0,2,0)};
        if (q == 1) out = {p8_cfg(0,0,0,0,1,0,2,0), p8_cfg(0,0,0,0,0,0,2,1), p8_cfg(0,0,1,0,0,0,2,0),
                           p8_cfg(1,0,0,0,0,0,2,0), p8_cfg(0,0,0,0,1,0,1,1), p8_cfg(0,0,0,0,0,0,1,2)};
        if (q == 2) out = {p8_cfg(0,0,0,0,0,0,2,0), p8_cfg(0,0,0,0,1,0,1,0), p8_cfg(0,0,0,0,0,0,1,1),
                           p8_cfg(0,0,1,0,0,0,1,0), p8_cfg(0,0,0,0,2,0,0,0), p8_cfg(0,0,1,0,1,0,0,0),
                           p8_cfg(0,0,2,0,0,0,0,0), p8_cfg(0,0,0,0,1,0,0,1), p8_cfg(1,0,1,0,0,0,0,0)};
        if (q == 3) out = {p8_cfg(0,0,0,0,0,0,1,0), p8_cfg(0,0,0,0,1,0,0,0), p8_cfg(0,0,1,0,0,0,0,0),
                           p8_cfg(1,0,0,0,0,0,0,0), p8_cfg(0,0,0,0,0,0,0,1)};
    } else if (Z == 123) {
        if (q == 0) out = {p8_cfg(0,0,1,0,0,0,2,2), p8_cfg(0,0,1,0,1,0,2,1), p8_cfg(0,0,2,0,0,0,2,1),
                           p8_cfg(1,0,0,0,0,0,2,2), p8_cfg(1,0,0,0,1,0,2,1), p8_cfg(0,0,0,0,1,0,2,2),
                           p8_cfg(0,0,0,0,2,0,2,1), p8_cfg(0,0,2,0,1,0,2,0), p8_cfg(0,0,0,0,0,0,2,2,1)};
        if (q == 1) out = {p8_cfg(0,0,1,0,0,0,2,1), p8_cfg(0,0,1,0,1,0,2,0), p8_cfg(0,0,2,0,0,0,2,0),
                           p8_cfg(0,0,0,0,1,0,2,1), p8_cfg(0,0,0,0,0,0,2,2), p8_cfg(1,0,0,0,0,0,2,1), p8_cfg(1,0,1,0,0,0,2,0)};
        if (q == 2) out = {p8_cfg(0,0,1,0,0,0,2,0), p8_cfg(0,0,2,0,0,0,1,0), p8_cfg(0,0,1,0,1,0,1,0),
                           p8_cfg(0,0,2,0,1,0,0,0), p8_cfg(0,0,3,0,0,0,0,0), p8_cfg(1,0,1,0,0,0,1,0),
                           p8_cfg(1,0,0,0,0,0,2,0), p8_cfg(0,0,0,0,1,0,2,0), p8_cfg(0,0,0,0,0,0,2,1)};
        if (q == 3) out = {p8_cfg(0,0,2,0,0,0,0,0), p8_cfg(0,0,1,0,1,0,0,0), p8_cfg(0,0,1,0,0,0,1,0),
                           p8_cfg(1,0,1,0,0,0,0,0), p8_cfg(2,0,0,0,0,0,0,0), p8_cfg(0,0,0,0,0,0,2,0), p8_cfg(1,0,0,0,0,0,1,0)};
        if (q == 4) out = {p8_cfg(0,0,1,0,0,0,0,0), p8_cfg(1,0,0,0,0,0,0,0), p8_cfg(0,0,0,0,1,0,0,0),
                           p8_cfg(0,0,0,0,0,0,1,0), p8_cfg(0,0,0,0,0,0,0,1)};
    } else if (Z == 124) {
        if (q == 0) out = {p8_cfg(0,0,2,0,0,0,2,2), p8_cfg(0,0,3,0,0,0,2,1), p8_cfg(0,0,2,0,1,0,2,1),
                           p8_cfg(1,0,1,0,0,0,2,2), p8_cfg(1,0,2,0,0,0,2,1), p8_cfg(2,0,0,0,0,0,2,2), p8_cfg(0,0,4,0,0,0,2,0)};
        if (q == 1) out = {p8_cfg(0,0,2,0,0,0,2,1), p8_cfg(0,0,3,0,0,0,2,0), p8_cfg(0,0,2,0,1,0,2,0),
                           p8_cfg(1,0,1,0,0,0,2,1), p8_cfg(1,0,2,0,0,0,2,0), p8_cfg(0,0,1,0,0,0,2,2)};
        if (q == 2) out = {p8_cfg(0,0,2,0,0,0,2,0), p8_cfg(0,0,3,0,0,0,1,0), p8_cfg(0,0,4,0,0,0,0,0),
                           p8_cfg(1,0,1,0,0,0,2,0), p8_cfg(1,0,2,0,0,0,1,0), p8_cfg(1,0,3,0,0,0,0,0),
                           p8_cfg(2,0,2,0,0,0,0,0), p8_cfg(0,0,3,0,1,0,0,0)};
        if (q == 3) out = {p8_cfg(0,0,3,0,0,0,0,0), p8_cfg(1,0,2,0,0,0,0,0), p8_cfg(2,0,1,0,0,0,0,0),
                           p8_cfg(3,0,0,0,0,0,0,0), p8_cfg(0,0,2,0,0,0,1,0), p8_cfg(0,0,2,0,1,0,0,0), p8_cfg(1,0,1,0,0,0,1,0)};
        if (q == 4) out = {p8_cfg(0,0,2,0,0,0,0,0), p8_cfg(1,0,1,0,0,0,0,0), p8_cfg(2,0,0,0,0,0,0,0),
                           p8_cfg(0,0,1,0,1,0,0,0), p8_cfg(0,0,1,0,0,0,1,0), p8_cfg(1,0,0,0,0,0,1,0)};
        if (q == 5) out = {p8_cfg(1,0,0,0,0,0,0,0), p8_cfg(0,0,1,0,0,0,0,0), p8_cfg(0,0,0,0,1,0,0,0), p8_cfg(0,0,0,0,0,0,1,0)};
    } else if (Z == 125) {
        if (q == 0) out = {p8_cfg(0,0,4,0,0,0,2,1), p8_cfg(0,0,3,0,0,0,2,2), p8_cfg(1,0,2,0,0,0,2,2),
                           p8_cfg(1,0,3,0,0,0,2,1), p8_cfg(2,0,1,0,0,0,2,2), p8_cfg(2,0,2,0,0,0,2,1),
                           p8_cfg(0,0,3,0,1,0,2,1), p8_cfg(1,0,4,0,0,0,2,0)};
        if (q == 1) out = {p8_cfg(0,0,4,0,0,0,2,0), p8_cfg(0,0,3,0,0,0,2,1), p8_cfg(1,0,3,0,0,0,2,0),
                           p8_cfg(1,0,2,0,0,0,2,1), p8_cfg(2,0,2,0,0,0,2,0), p8_cfg(2,0,1,0,0,0,2,1)};
        if (q == 2) out = {p8_cfg(1,0,2,0,0,0,2,0), p8_cfg(1,0,3,0,0,0,1,0), p8_cfg(1,0,4,0,0,0,0,0),
                           p8_cfg(2,0,1,0,0,0,2,0), p8_cfg(2,0,2,0,0,0,1,0), p8_cfg(2,0,3,0,0,0,0,0),
                           p8_cfg(0,0,3,0,0,0,2,0), p8_cfg(0,0,4,0,0,0,1,0), p8_cfg(0,0,5,0,0,0,0,0)};
        if (q == 3) out = {p8_cfg(1,0,3,0,0,0,0,0), p8_cfg(2,0,2,0,0,0,0,0), p8_cfg(3,0,1,0,0,0,0,0),
                           p8_cfg(4,0,0,0,0,0,0,0), p8_cfg(0,0,4,0,0,0,0,0), p8_cfg(1,0,2,0,0,0,1,0), p8_cfg(2,0,1,0,0,0,1,0)};
        if (q == 4) out = {p8_cfg(1,0,2,0,0,0,0,0), p8_cfg(2,0,1,0,0,0,0,0), p8_cfg(3,0,0,0,0,0,0,0),
                           p8_cfg(0,0,3,0,0,0,0,0), p8_cfg(1,0,1,0,0,0,1,0)};
        if (q == 5) out = {p8_cfg(2,0,0,0,0,0,0,0), p8_cfg(1,0,1,0,0,0,0,0), p8_cfg(0,0,2,0,0,0,0,0), p8_cfg(1,0,0,0,0,0,1,0)};
        if (q == 6) out = {p8_cfg(1,0,0,0,0,0,0,0), p8_cfg(0,0,1,0,0,0,0,0), p8_cfg(0,0,0,0,1,0,0,0), p8_cfg(0,0,0,0,0,0,1,0)};
    } else if (Z == 126) {
        if (q == 0) out = {p8_cfg(1,0,4,0,0,0,2,1), p8_cfg(2,0,2,0,0,0,2,2), p8_cfg(2,0,3,0,0,0,2,1),
                           p8_cfg(1,0,3,0,0,0,2,2), p8_cfg(0,0,4,0,0,0,2,2), p8_cfg(3,0,1,0,0,0,2,2)};
        if (q == 1) out = {p8_cfg(2,0,2,0,0,0,2,1), p8_cfg(2,0,3,0,0,0,2,0), p8_cfg(1,0,4,0,0,0,2,0), p8_cfg(3,0,2,0,0,0,2,0)};
        if (q == 4) out = {p8_cfg(4,0,0,0,0,0,0,0), p8_cfg(3,0,1,0,0,0,0,0), p8_cfg(2,0,2,0,0,0,0,0)};
        if (q == 6) out = {p8_cfg(2,0,0,0,0,0,0,0), p8_cfg(1,0,1,0,0,0,0,0), p8_cfg(0,0,2,0,0,0,0,0)};
    } else if (Z == 133) {
        if (q == 0) out = {p8_cfg(8,0,3,0,0,0,2,2), p8_cfg(8,1,2,0,0,0,2,2), p8_cfg(8,2,1,0,0,0,2,2),
                           p8_cfg(8,0,4,0,0,0,2,1), p8_cfg(8,1,3,0,0,0,2,1), p8_cfg(8,0,2,0,1,0,2,2),
                           p8_cfg(7,0,4,0,0,0,2,2), p8_cfg(8,3,0,0,0,0,2,2)};
        if (q == 1) out = {p8_cfg(8,0,3,0,0,0,2,1), p8_cfg(8,0,2,0,0,0,2,2), p8_cfg(8,1,1,0,0,0,2,2),
                           p8_cfg(8,1,2,0,0,0,2,1), p8_cfg(8,1,3,0,0,0,2,0), p8_cfg(8,2,2,0,0,0,2,0),
                           p8_cfg(8,0,4,0,0,0,2,0), p8_cfg(8,2,0,0,0,0,2,2)};
        if (q == 2) out = {p8_cfg(8,0,3,0,0,0,2,0), p8_cfg(8,1,2,0,0,0,2,0), p8_cfg(8,2,1,0,0,0,2,0),
                           p8_cfg(8,3,0,0,0,0,2,0), p8_cfg(8,0,1,0,0,0,2,2), p8_cfg(8,1,0,0,0,0,2,2),
                           p8_cfg(8,2,3,0,0,0,0,0), p8_cfg(8,3,2,0,0,0,0,0), p8_cfg(8,4,1,0,0,0,0,0), p8_cfg(8,5,0,0,0,0,0,0)};
        if (q == 3) out = {p8_cfg(8,4,0,0,0,0,0,0), p8_cfg(8,3,1,0,0,0,0,0), p8_cfg(8,2,2,0,0,0,0,0),
                           p8_cfg(8,1,3,0,0,0,0,0), p8_cfg(8,0,4,0,0,0,0,0), p8_cfg(8,2,0,0,0,0,2,0),
                           p8_cfg(8,1,1,0,0,0,2,0), p8_cfg(8,0,2,0,0,0,2,0), p8_cfg(8,0,0,0,0,0,2,2)};
        if (q == 4) out = {p8_cfg(8,3,0,0,0,0,0,0), p8_cfg(8,2,1,0,0,0,0,0), p8_cfg(8,1,2,0,0,0,0,0),
                           p8_cfg(8,0,3,0,0,0,0,0), p8_cfg(8,1,0,0,0,0,2,0), p8_cfg(8,0,1,0,0,0,2,0)};
        if (q == 5) out = {p8_cfg(8,2,0,0,0,0,0,0), p8_cfg(8,1,1,0,0,0,0,0), p8_cfg(8,0,2,0,0,0,0,0), p8_cfg(8,0,0,0,0,0,2,0)};
        if (q == 6) out = {p8_cfg(8,1,0,0,0,0,0,0), p8_cfg(8,0,1,0,0,0,0,0), p8_cfg(8,0,0,0,0,0,1,0), p8_cfg(7,0,2,0,0,0,0,0)};
    } else if (Z == 134) {
        if (q == 0) out = {p8_cfg(8,0,4,0,0,0,2,2), p8_cfg(8,1,3,0,0,0,2,2), p8_cfg(8,2,2,0,0,0,2,2),
                           p8_cfg(8,3,1,0,0,0,2,2), p8_cfg(8,0,5,0,0,0,2,1), p8_cfg(8,1,4,0,0,0,2,1),
                           p8_cfg(8,0,3,0,1,0,2,2), p8_cfg(7,0,5,0,0,0,2,2), p8_cfg(8,4,0,0,0,0,2,2)};
        if (q == 1) out = {p8_cfg(8,0,4,0,0,0,2,1), p8_cfg(8,0,3,0,0,0,2,2), p8_cfg(8,1,2,0,0,0,2,2),
                           p8_cfg(8,1,3,0,0,0,2,1), p8_cfg(8,1,4,0,0,0,2,0), p8_cfg(8,2,3,0,0,0,2,0),
                           p8_cfg(8,0,5,0,0,0,2,0), p8_cfg(8,2,1,0,0,0,2,2)};
        if (q == 2) out = {p8_cfg(8,0,4,0,0,0,2,0), p8_cfg(8,1,3,0,0,0,2,0), p8_cfg(8,2,2,0,0,0,2,0),
                           p8_cfg(8,3,1,0,0,0,2,0), p8_cfg(8,4,0,0,0,0,2,0), p8_cfg(8,0,2,0,0,0,2,2),
                           p8_cfg(8,1,1,0,0,0,2,2), p8_cfg(8,3,3,0,0,0,0,0), p8_cfg(8,4,2,0,0,0,0,0),
                           p8_cfg(8,5,1,0,0,0,0,0), p8_cfg(8,6,0,0,0,0,0,0)};
        if (q == 3) out = {p8_cfg(8,5,0,0,0,0,0,0), p8_cfg(8,4,1,0,0,0,0,0), p8_cfg(8,3,2,0,0,0,0,0),
                           p8_cfg(8,2,3,0,0,0,0,0), p8_cfg(8,1,4,0,0,0,0,0), p8_cfg(8,0,5,0,0,0,0,0),
                           p8_cfg(8,3,0,0,0,0,2,0), p8_cfg(8,2,1,0,0,0,2,0), p8_cfg(8,1,2,0,0,0,2,0), p8_cfg(8,0,3,0,0,0,2,0)};
        if (q == 4) out = {p8_cfg(8,4,0,0,0,0,0,0), p8_cfg(8,3,1,0,0,0,0,0), p8_cfg(8,2,2,0,0,0,0,0),
                           p8_cfg(8,1,3,0,0,0,0,0), p8_cfg(8,0,4,0,0,0,0,0), p8_cfg(8,2,0,0,0,0,2,0),
                           p8_cfg(8,1,1,0,0,0,2,0), p8_cfg(8,0,2,0,0,0,2,0)};
        if (q == 5) out = {p8_cfg(8,3,0,0,0,0,0,0), p8_cfg(8,2,1,0,0,0,0,0), p8_cfg(8,1,2,0,0,0,0,0),
                           p8_cfg(8,0,3,0,0,0,0,0), p8_cfg(8,1,0,0,0,0,2,0), p8_cfg(8,0,1,0,0,0,2,0)};
        if (q == 6) out = {p8_cfg(8,2,0,0,0,0,0,0), p8_cfg(8,1,1,0,0,0,0,0), p8_cfg(8,0,2,0,0,0,0,0), p8_cfg(8,0,0,0,0,0,2,0)};
    }
    return out;
}

int main(int argc, char** argv) {
    if (!std::getenv("OMP_NUM_THREADS")) omp_set_num_threads(8);
    std::string out_json = "superheavy_atomic_results.json";
    std::vector<int> filter_Z;
    bool run_iso = true;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--out" && i + 1 < argc) { out_json = argv[++i]; }
        else if (a == "--no-iso") { run_iso = false; }
        else { filter_Z.push_back(std::atoi(argv[i])); }
    }
    struct Target { int Z, A; std::string sym; std::vector<int> qs; };
    std::vector<Target> all_targets = {
        {121, 305, "E121", {0,1,2,3,4,5,6}},
        {122, 308, "E122", {0,1,2,3,4,5,6}},
        {123, 310, "E123", {0,1,2,3,4,5,6}},
        {124, 312, "E124", {0,1,2,3,4,5,6}},
        {125, 316, "E125", {0,1,2,3,4,5,6}},
        {126, 320, "E126", {0,1,4,6}},
        {133, 340, "E133", {0,1,2,3,4,5,6}},
        {134, 344, "E134", {0,1,2,3,4,5,6}},
    };
    std::vector<Target> targets;
    for (const auto& t : all_targets) {
        if (filter_Z.empty() || std::find(filter_Z.begin(), filter_Z.end(), t.Z) != filter_Z.end())
            targets.push_back(t);
    }

    std::ofstream jf(out_json);
    jf << std::fixed << std::setprecision(6) << "{\n  \"elements\": [\n";

    std::cout << "=====================================================================\n"
              << " 4-COMPONENT DCB+QED+CI+sMBPT2(RPA) PERIOD-8 SUPERHEAVY ATOMIC SURVEY\n"
              << "=====================================================================" << std::endl;

    for (size_t ti = 0; ti < targets.size(); ++ti) {
        const auto& T = targets[ti];
        double t_el = omp_get_wtime();
        RelativisticAtomSolver sol;
        sol.init_atom(T.Z, T.A, 5, 50.0, 48, false);
        std::cout << "\n>>> " << T.sym << " (Z=" << T.Z << ", A=" << T.A
                  << ", R_rms=" << std::setprecision(4) << sol.nuc.r_rms_fm << " fm) <<<" << std::endl;

        jf << "    {\n"
           << "      \"symbol\": \"" << T.sym << "\", \"Z\": " << T.Z << ", \"A\": " << T.A
           << ", \"R_rms_fm\": " << sol.nuc.r_rms_fm << ",\n      \"charges\": [\n";

        std::map<int, SolvedCand> gs_by_q;
        for (size_t qi = 0; qi < T.qs.size(); ++qi) {
            int q = T.qs[qi];
            auto cands = get_candidates(T.Z, q);
            std::vector<SolvedCand> solved(cands.size());
            std::vector<AtomResult> stage1_res(cands.size());

            // Stage 1: Fast exact 4c-DCB+QED+CI for ALL candidate configurations
            for (size_t ci = 0; ci < cands.size(); ++ci) {
                auto cfg = noble_core(cands[ci].core_Z);
                for (auto s : cands[ci].val) cfg.push_back(s);
                auto r = sol.solve_config(cfg, false, 65, 1e-8);
                double e_ci = sol.compute_open_shell_multiplet_shift(r);
                SolvedCand sc;
                sc.label = cands[ci].label;
                sc.E_DC = r.E_DC; sc.E_DCB = r.E_DCB; sc.E_DCBQ = r.E_DCBQ;
                sc.d_Breit = r.E_Breit; sc.d_QED = r.E_Uehl + r.E_SE;
                sc.d_CI = e_ci; sc.E_CI = r.E_DCBQ + e_ci;
                sc.converged = r.converged;
                // Record outermost core <r> (7p3/2 is index 30 for [Og]) and valence orbitals
                int og_end = (int)noble_core(118).size();
                if ((int)r.orbitals.size() >= og_end) sc.r_outer_core = r.orbitals[og_end - 1].r_exp;
                else sc.r_outer_core = r.orbitals.back().r_exp;
                for (size_t oi = (size_t)std::min(og_end, (int)r.orbitals.size()); oi < r.orbitals.size(); ++oi) {
                    const auto& ob = r.orbitals[oi];
                    sc.val_orbs.push_back({orb_name(ob.n, ob.kappa), ob.q, ob.eps * HA_TO_EV, ob.r_exp});
                }
                solved[ci] = sc;
                stage1_res[ci] = std::move(r);
            }

            // Sort indices by Stage-1 E_CI (lowest first)
            std::vector<size_t> order(cands.size());
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return solved[a].E_CI < solved[b].E_CI; });

            // Stage 2: Full positive-energy DKB spectrum + RPA-screened MBPT2 on top candidates (up to 4 within 4.0 eV)
            double e1_min = solved[order[0]].E_CI;
            int n_polish = 0;
            for (size_t idx : order) {
                if (n_polish >= 4) break;
                if (n_polish >= 1 && (solved[idx].E_CI - e1_min) * HA_TO_EV > 4.0) break;
                auto cfg = noble_core(cands[idx].core_Z);
                for (auto s : cands[idx].val) cfg.push_back(s);
                auto r = sol.solve_config(cfg, true, 70, 1e-9);
                double e_ci = sol.compute_open_shell_multiplet_shift(r);
                // Continuous outer-sp (7s, 7p1/2, 7p3/2 = idx 28..30) + valence correlation
                double m2 = sol.compute_mbpt2_energy(r, 28, 28, 8, true);
                solved[idx].E_DC = r.E_DC; solved[idx].E_DCB = r.E_DCB; solved[idx].E_DCBQ = r.E_DCBQ;
                solved[idx].d_CI = e_ci; solved[idx].E_CI = r.E_DCBQ + e_ci;
                solved[idx].d_M2 = m2; solved[idx].E_M2 = r.E_DCBQ + e_ci + m2;
                solved[idx].has_m2 = true; solved[idx].converged = r.converged;
                n_polish++;
            }

            // Re-sort polished candidates by E_M2 to pick correlated ground state
            std::vector<size_t> pol_idx;
            for (size_t idx : order) if (solved[idx].has_m2) pol_idx.push_back(idx);
            std::sort(pol_idx.begin(), pol_idx.end(), [&](size_t a, size_t b) { return solved[a].E_M2 < solved[b].E_M2; });
            const auto& best = solved[pol_idx[0]];
            gs_by_q[q] = best;

            std::cout << "  q=+" << q << " GS: " << std::left << std::setw(30) << best.label
                      << " | E_M2=" << std::fixed << std::setprecision(4) << best.E_M2 << " Ha"
                      << " | dE_2nd(CI/M2)=";
            if (pol_idx.size() >= 2) {
                const auto& sec = solved[pol_idx[1]];
                std::cout << std::setprecision(3) << (sec.E_CI - best.E_CI) * HA_TO_EV << "/"
                          << (sec.E_M2 - best.E_M2) * HA_TO_EV << " eV [" << sec.label << "]";
            } else {
                std::cout << "single";
            }
            std::cout << std::endl;
            if (q == 0 || q == 3 || q == 4 || q == 6) {
                std::cout << "       val orbs (eps eV, <r> a0): ";
                for (const auto& [onm, oq, oep, orx] : best.val_orbs)
                    std::cout << onm << "^" << oq << "(" << std::setprecision(2) << oep << "," << orx << ") ";
                std::cout << "| <r>_7p3/2=" << std::setprecision(3) << best.r_outer_core << std::endl;
            }

            // Write JSON record for this charge state
            jf << "        {\n          \"q\": " << q << ", \"gs_label\": \"" << best.label << "\",\n"
               << "          \"E_DC\": " << best.E_DC << ", \"E_DCB\": " << best.E_DCB
               << ", \"E_DCBQ\": " << best.E_DCBQ << ", \"E_CI\": " << best.E_CI << ", \"E_M2\": " << best.E_M2 << ",\n"
               << "          \"r_outer_core\": " << best.r_outer_core << ",\n"
               << "          \"val_orbs\": [";
            for (size_t k = 0; k < best.val_orbs.size(); ++k) {
                auto [onm, oq, oep, orx] = best.val_orbs[k];
                jf << "{\"orb\":\"" << onm << "\",\"q\":" << oq << ",\"eps_eV\":" << oep << ",\"r_a0\":" << orx << "}"
                   << (k + 1 < best.val_orbs.size() ? "," : "");
            }
            jf << "],\n          \"competitors\": [";
            for (size_t k = 0; k < pol_idx.size(); ++k) {
                const auto& sc = solved[pol_idx[k]];
                jf << "{\"label\":\"" << sc.label << "\",\"dE_DCBQ_eV\":" << (sc.E_DCBQ - best.E_DCBQ) * HA_TO_EV
                   << ",\"dE_CI_eV\":" << (sc.E_CI - best.E_CI) * HA_TO_EV
                   << ",\"dE_M2_eV\":" << (sc.E_M2 - best.E_M2) * HA_TO_EV << "}"
                   << (k + 1 < pol_idx.size() ? "," : "");
            }
            jf << "]\n        }" << (qi + 1 < T.qs.size() ? "," : "") << "\n";
        }

        // Print IP1..IP6 summary
        std::cout << "  --- Successive IPs (eV) for " << T.sym << " [" << std::setprecision(1) << omp_get_wtime() - t_el << "s] ---\n";
        jf << "      ],\n      \"IPs_eV\": {";
        bool first_ip = true;
        for (int q = 0; q < 6; ++q) {
            if (gs_by_q.count(q) && gs_by_q.count(q + 1)) {
                double ip_dc = (gs_by_q[q + 1].E_DC - gs_by_q[q].E_DC) * HA_TO_EV;
                double ip_ci = (gs_by_q[q + 1].E_CI - gs_by_q[q].E_CI) * HA_TO_EV;
                double ip_m2 = (gs_by_q[q + 1].E_M2 - gs_by_q[q].E_M2) * HA_TO_EV;
                std::cout << "    IP" << (q + 1) << ": DC=" << std::setprecision(3) << ip_dc
                          << ", DCBQ+CI=" << ip_ci << ", +sMBPT2=" << ip_m2 << " eV" << std::endl;
                if (!first_ip) jf << ", ";
                jf << "\"IP" << (q + 1) << "\": {\"DC\":" << ip_dc << ",\"DCBQ_CI\":" << ip_ci << ",\"sMBPT2\":" << ip_m2 << "}";
                first_ip = false;
            }
        }
        jf << "}\n    }" << (ti + 1 < targets.size() ? "," : "") << "\n";
    }

    // Finite-Nuclear-Size Isotope Sensitivity Check (Delta A = +10 / +12 nucleons)
    jf << "  ],\n  \"isotope_sensitivity\": [\n";
    if (run_iso) {
    std::cout << "\n=== FINITE-NUCLEAR-SIZE ISOTOPE SENSITIVITY CHECK ===" << std::endl;
    struct IsoCheck { int Z, A1, A2; std::string sym; CandConfig c_gs, c_alt, c_ion; };
    std::vector<IsoCheck> isos = {
        {121, 305, 315, "E121", p8_cfg(0,0,0,0,0,0,2,1), p8_cfg(0,0,0,0,1,0,2,0), p8_cfg(0,0,0,0,0,0,2,0)},
        {125, 316, 326, "E125", p8_cfg(1,0,3,0,0,0,2,1), p8_cfg(0,0,4,0,0,0,2,1), p8_cfg(1,0,2,0,0,0,2,1)},
        {133, 340, 352, "E133", p8_cfg(8,0,3,0,0,0,2,2), p8_cfg(8,1,2,0,0,0,2,2), p8_cfg(8,0,3,0,0,0,2,1)},
        {134, 344, 356, "E134", p8_cfg(8,0,4,0,0,0,2,2), p8_cfg(8,1,3,0,0,0,2,2), p8_cfg(8,0,4,0,0,0,2,1)},
    };
    for (size_t i = 0; i < isos.size(); ++i) {
        const auto& ic = isos[i];
        RelativisticAtomSolver s1, s2;
        s1.init_atom(ic.Z, ic.A1, 5, 50.0, 48, false);
        s2.init_atom(ic.Z, ic.A2, 5, 50.0, 48, false);
        auto eval_pair = [](const RelativisticAtomSolver& s, const CandConfig& c1, const CandConfig& c2, const CandConfig& ci) {
            auto mk = [](const CandConfig& c) { auto v = noble_core(c.core_Z); for (auto x : c.val) v.push_back(x); return v; };
            auto r1 = s.solve_config(mk(c1), false), r2 = s.solve_config(mk(c2), false), ri = s.solve_config(mk(ci), false);
            double gap = ((r2.E_DCBQ + s.compute_open_shell_multiplet_shift(r2)) - (r1.E_DCBQ + s.compute_open_shell_multiplet_shift(r1))) * HA_TO_EV;
            double ip1 = ((ri.E_DCBQ + s.compute_open_shell_multiplet_shift(ri)) - (r1.E_DCBQ + s.compute_open_shell_multiplet_shift(r1))) * HA_TO_EV;
            return std::make_pair(gap, ip1);
        };
        auto [g1, ip1] = eval_pair(s1, ic.c_gs, ic.c_alt, ic.c_ion);
        auto [g2, ip2] = eval_pair(s2, ic.c_gs, ic.c_alt, ic.c_ion);
        std::cout << "  " << ic.sym << " (A=" << ic.A1 << "->" << ic.A2
                  << ", dR_rms=" << std::setprecision(4) << (s2.nuc.r_rms_fm - s1.nuc.r_rms_fm) << " fm): "
                  << "d(gap)=" << (g2 - g1) * 1000.0 << " meV, d(IP1)=" << (ip2 - ip1) * 1000.0 << " meV" << std::endl;
        jf << "    {\"symbol\":\"" << ic.sym << "\",\"A1\":" << ic.A1 << ",\"A2\":" << ic.A2
           << ",\"dR_rms_fm\":" << (s2.nuc.r_rms_fm - s1.nuc.r_rms_fm)
           << ",\"d_gap_meV\":" << (g2 - g1) * 1000.0 << ",\"d_IP1_meV\":" << (ip2 - ip1) * 1000.0 << "}"
           << (i + 1 < isos.size() ? "," : "") << "\n";
    }
    }
    jf << "  ]\n}\n";
    jf.close();
    std::cout << "=== SUPERHEAVY SURVEY COMPLETE ===" << std::endl;
    return 0;
}
