#include "rigorous_ks.hpp"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>
#include <map>
#include <omp.h>

static constexpr int M_MODES = 20;
static constexpr int P_ORD   = 9;
static constexpr int N_DIM   = 2 * M_MODES; // 40
static constexpr double NU_TAIL = 1.15;
static constexpr double H_STEP  = 0.0020;

using KS   = RigorousKS<M_MODES, P_ORD>;
using VecI = KS::VecI;
using VecD = KS::VecD;
using MatI = KS::MatI;
using MatD = KS::MatD;

// Rigorous general matrix inverse via Neumann series on I - Pinv * A
struct RigorousMatInv {
    MatD Pinv;
    double factor; // alpha / (1 - alpha)
    bool ok;
    RigorousMatInv() : factor(0.0), ok(false) {}
    explicit RigorousMatInv(const MatD& A_in) : factor(0.0), ok(false) {
        std::fesetround(FE_TONEAREST);
        MatD A = A_in;
        for (int i = 0; i < N_DIM; ++i)
            for (int j = 0; j < N_DIM; ++j) Pinv[i][j] = (i == j) ? 1.0 : 0.0;
        bool gok = true;
        for (int col = 0; col < N_DIM; ++col) {
            int piv = col; double mx = std::abs(A[col][col]);
            for (int r = col + 1; r < N_DIM; ++r)
                if (std::abs(A[r][col]) > mx) { mx = std::abs(A[r][col]); piv = r; }
            if (mx < 1e-14) { gok = false; break; }
            std::swap(A[col], A[piv]); std::swap(Pinv[col], Pinv[piv]);
            double inv = 1.0 / A[col][col];
            for (int c = 0; c < N_DIM; ++c) { A[col][c] *= inv; Pinv[col][c] *= inv; }
            for (int r = 0; r < N_DIM; ++r) {
                if (r == col) continue;
                double f = A[r][col];
                for (int c = 0; c < N_DIM; ++c) { A[r][c] -= f * A[col][c]; Pinv[r][c] -= f * Pinv[col][c]; }
            }
        }
        init_rounding_upward();
        if (!gok) return;
        double alpha = 0.0;
        for (int i = 0; i < N_DIM; ++i) {
            double rsum = 0.0;
            for (int j = 0; j < N_DIM; ++j) {
                Ival e = (i == j) ? Ival(1.0) : Ival(0.0);
                for (int k = 0; k < N_DIM; ++k) e -= smul(Pinv[i][k], Ival(A_in[k][j]));
                rsum = add_up(rsum, e.abs_max());
            }
            if (rsum > alpha) alpha = rsum;
        }
        if (!(alpha < 0.05)) return;
        factor = div_up(alpha, sub_dn(1.0, alpha));
        ok = true;
    }

    VecI apply(const VecI& v) const {
        VecI w; double winf = 0.0;
        for (int i = 0; i < N_DIM; ++i) {
            Ival s(0.0);
            for (int j = 0; j < N_DIM; ++j) s += smul(Pinv[i][j], v[j]);
            w[i] = s; winf = std::max(winf, s.abs_max());
        }
        double err = mul_up(factor, winf);
        Ival eiv(-err, err);
        for (int i = 0; i < N_DIM; ++i) w[i] += eiv;
        return w;
    }
};

struct Node {
    std::string name;
    int main_id;      // 0..6 for main boxes on global Sigma_0, -1 for intermediate
    int sec_owner;    // node index owning exact affine section (u_sec, et_sec, ex_sec)
    VecD u;
    MatD U;
    double R_tail;
    RigorousMatInv Uinv;
    VecI u_sec_iv, et_sec_iv, ex_sec_iv; // exact point intervals of section (u_sec, U[:,0], U[:,1])
    Ival Ginv00, Ginv01, Ginv10, Ginv11; // rigorous inverse of 2x2 Gram matrix of (et_sec, ex_sec)
    VecI full_box;                       // rigorous enclosure of K_v in R^N (including exact section projection)
    std::array<Ival, 8> inv_c;           // |c_1|..|c_8| O(2)-invariants on K_v
    double col_norm_s0, col_norm_s1;
};

struct Edge {
    int src;
    bool use_R;
    double T;
    double th;
    std::vector<int> targets;
};

static Ival idot(const VecI& a, const VecI& b) {
    Ival s(0.0);
    for (int i = 0; i < N_DIM; ++i) s += a[i] * b[i];
    return s;
}

static VecI apply_o2_vec(const KS& ks, const VecI& v, bool use_R, const Ival& theta) {
    VecI out;
    for (int k = 1; k <= M_MODES; ++k) {
        Ival ur = use_R ? -v[2*(k-1)] : v[2*(k-1)];
        Ival ui = v[2*(k-1)+1];
        Ival ang = Ival((double)k) * ks.q * theta;
        Ival sn, cs; isincos(ang, sn, cs);
        out[2*(k-1)]   = cs * ur - sn * ui;
        out[2*(k-1)+1] = sn * ur + cs * ui;
    }
    return out;
}

static void apply_o2_state(const KS& ks, KS::State& st, bool use_R, double theta0) {
    std::array<Ival, M_MODES+1> cs_iv, sn_iv;
    for (int k = 1; k <= M_MODES; ++k) {
        Ival ang = Ival((double)k) * ks.q * Ival(theta0);
        isincos(ang, sn_iv[k], cs_iv[k]);
    }
    auto rot_vec_iv = [&](const VecI& v) {
        VecI out;
        for (int k = 1; k <= M_MODES; ++k) {
            Ival ur = use_R ? -v[2*(k-1)] : v[2*(k-1)];
            Ival ui = v[2*(k-1)+1];
            out[2*(k-1)]   = cs_iv[k] * ur - sn_iv[k] * ui;
            out[2*(k-1)+1] = sn_iv[k] * ur + cs_iv[k] * ui;
        }
        return out;
    };
    VecI x_iv; for (int i = 0; i < N_DIM; ++i) x_iv[i] = Ival(st.x[i]);
    VecI gx = rot_vec_iv(x_iv);
    VecD x_new; for (int i = 0; i < N_DIM; ++i) x_new[i] = gx[i].mid();
    VecI z_err; for (int i = 0; i < N_DIM; ++i) z_err[i] = gx[i] - Ival(x_new[i]);
    MatD C_new, Q_new;
    for (int j = 0; j < N_DIM; ++j) {
        VecI colC, colQ;
        for (int i = 0; i < N_DIM; ++i) { colC[i] = Ival(st.C[i][j]); colQ[i] = Ival(st.Q[i][j]); }
        VecI gC = rot_vec_iv(colC), gQ = rot_vec_iv(colQ);
        for (int i = 0; i < N_DIM; ++i) {
            C_new[i][j] = gC[i].mid();
            Q_new[i][j] = gQ[i].mid();
            z_err[i] += (gC[i] - Ival(C_new[i][j])) * st.r0[j];
            z_err[i] += (gQ[i] - Ival(Q_new[i][j])) * st.r[j];
        }
    }
    KS::OrthoInv Qinv(Q_new);
    if (!Qinv.ok) { std::fprintf(stderr, "FATAL: Q_new ortho inv failed\n"); std::abort(); }
    VecI r_add = Qinv.apply(z_err);
    for (int i = 0; i < N_DIM; ++i) st.r[i] += r_add[i];
    st.x = x_new; st.C = C_new; st.Q = Q_new;
}

static VecI ks_dx_iv(const KS& ks, const VecI& v) {
    VecI out;
    for (int k = 1; k <= M_MODES; ++k) {
        out[2*(k-1)]   = -ks.kq_iv[k] * v[2*(k-1)+1];
        out[2*(k-1)+1] =  ks.kq_iv[k] * v[2*(k-1)];
    }
    return out;
}

// Compute exact section projection intervals (alpha_t, alpha_x) for a sub-box z_iv[2..N-1] of node nd
// Uses exact column-by-column dot products BEFORE multiplying by z_iv[j] to preserve orthogonality (no wrapping!)
static void compute_section_alpha(const Node& nd, const VecI& z_iv, Ival& at_out, Ival& ax_out) {
    VecI diff0;
    for (int i = 0; i < N_DIM; ++i) diff0[i] = Ival(nd.u[i]) - nd.u_sec_iv[i];
    Ival r0 = -idot(diff0, nd.et_sec_iv);
    Ival r1 = -idot(diff0, nd.ex_sec_iv);
    for (int j = 2; j < N_DIM; ++j) {
        if (z_iv[j].is_zero()) continue;
        VecI col; for (int i = 0; i < N_DIM; ++i) col[i] = Ival(nd.U[i][j]);
        r0 -= idot(col, nd.et_sec_iv) * z_iv[j];
        r1 -= idot(col, nd.ex_sec_iv) * z_iv[j];
    }
    at_out = nd.Ginv00 * r0 + nd.Ginv01 * r1;
    ax_out = nd.Ginv10 * r0 + nd.Ginv11 * r1;
}

// Rigorous lower bound on squared Euclidean distance on modes 1..K_CHK between tau_th R^{use_R} A and B
static constexpr int K_O2_CHK = 8;
static double modes_d2_lo(const KS& ks, const VecI& A, const VecI& B, bool use_R, const Ival& th) {
    Ival s(0.0);
    for (int k = 1; k <= K_O2_CHK; ++k) {
        Ival ur = use_R ? -A[2*(k-1)] : A[2*(k-1)];
        Ival ui = A[2*(k-1)+1];
        Ival ang = Ival((double)k) * ks.q * th;
        Ival sn, cs; isincos(ang, sn, cs);
        Ival dr = (cs * ur - sn * ui) - B[2*(k-1)];
        Ival di = (sn * ur + cs * ui) - B[2*(k-1)+1];
        s += sqr(dr) + sqr(di);
    }
    return s.lo;
}

// Verify A and B are strictly disjoint under tau_th R^{use_R} for all th in [th_lo, th_hi], returning min d2_lo (>0 iff pass)
static bool check_angle_range_disjoint(const KS& ks, const VecI& A, const VecI& B, bool use_R,
                                       double th_lo, double th_hi, int n_init, double& min_d2_out) {
    struct Seg { double a, b; int depth; };
    std::vector<Seg> stk;
    stk.reserve(n_init + 32);
    for (int i = 0; i < n_init; ++i) {
        double a = add_dn(th_lo, mul_dn(sub_dn(th_hi, th_lo), div_dn((double)i, (double)n_init)));
        double b = add_up(th_lo, mul_up(sub_up(th_hi, th_lo), div_up((double)(i + 1), (double)n_init)));
        if (i == 0) a = th_lo;
        if (i == n_init - 1) b = th_hi;
        stk.push_back({a, b, 0});
    }
    double min_d2 = 1e30;
    while (!stk.empty()) {
        auto seg = stk.back(); stk.pop_back();
        double d2 = modes_d2_lo(ks, A, B, use_R, Ival(seg.a, seg.b));
        if (d2 > 0.0) {
            if (d2 < min_d2) min_d2 = d2;
        } else {
            if (seg.depth >= 12 || sub_up(seg.b, seg.a) < 1e-6) {
                min_d2_out = 0.0;
                return false;
            }
            double m = 0.5 * (seg.a + seg.b);
            stk.push_back({seg.a, m, seg.depth + 1});
            stk.push_back({m, seg.b, seg.depth + 1});
        }
    }
    min_d2_out = min_d2;
    return true;
}

// Check if box Y is strictly O(2)-disjoint from all main boxes (main_id >= 0)
// (If excl_local is true, excludes R=0, theta in [-th_loc, th_loc] mod 22, which is handled by det J != 0)
static bool check_o2_disjoint_all_main(const KS& ks, const VecI& Y, const std::vector<Node>& nodes,
                                       int n_main, bool excl_local = false, double th_loc = 0.05) {
    std::array<Ival, 8> yinv;
    for (int k = 0; k < 8; ++k) {
        Ival rk = sqr(Y[2*k]) + sqr(Y[2*k+1]);
        yinv[k] = Ival(sqrt_dn(rk.lo), sqrt_up(rk.hi));
    }
    for (int b = 0; b < n_main; ++b) {
        // Fast O(2)-invariant prefilter on |c_1|..|c_8|!
        bool inv_disj = false;
        for (int k = 0; k < 8; ++k) {
            if (yinv[k].hi < nodes[b].inv_c[k].lo || nodes[b].inv_c[k].hi < yinv[k].lo) {
                inv_disj = true; break;
            }
        }
        if (inv_disj) continue;
        // Exact angle-cover check on modes 1..8!
        double md2 = 0.0;
        if (!check_angle_range_disjoint(ks, Y, nodes[b].full_box, true, 0.0, 22.0, 64, md2)) return false;
        if (excl_local) {
            if (!check_angle_range_disjoint(ks, Y, nodes[b].full_box, false, th_loc, sub_dn(22.0, th_loc), 64, md2)) return false;
        } else {
            if (!check_angle_range_disjoint(ks, Y, nodes[b].full_box, false, 0.0, 22.0, 64, md2)) return false;
        }
    }
    return true;
}

// Check strict local transversality (0 not in det J of (t, theta) -> (<w - u0, et>, <w - u0, ex>)) on hull Y_loc
static bool check_local_transversality(const KS& ks, const VecI& Y_loc, double R_loc,
                                       const Node& sec_node, bool use_R, const Ival& th_iv) {
    VecI W = apply_o2_vec(ks, Y_loc, use_R, th_iv);
    VecI nlW, FW; ks.nonlin(W, nlW);
    std::array<double, M_MODES+1> tbW; ks.bound_tau(W, R_loc, tbW);
    for (int k = 1; k <= M_MODES; ++k) for (int c = 0; c < 2; ++c) {
        int idx = 2*(k-1) + c;
        FW[idx] = ks.lam[k] * W[idx] + nlW[idx] + Ival(-tbW[k], tbW[k]);
    }
    VecI dxW = ks_dx_iv(ks, W);
    Ival J00 = idot(FW, sec_node.et_sec_iv), J01 = idot(dxW, sec_node.et_sec_iv);
    Ival J10 = idot(FW, sec_node.ex_sec_iv), J11 = idot(dxW, sec_node.ex_sec_iv);
    Ival detJ = J00 * J11 - J01 * J10;
    return (detJ.lo > 0.0 || detJ.hi < 0.0);
}

struct SubBox {
    double u_lo, u_hi;
    double s0_lo, s0_hi;
    double s1_lo, s1_hi;
};

struct SliceResult {
    bool ok;
    Ival T_iv, th_iv;
    std::vector<VecI> z_outs; // one per target of the edge (1 or 2)
    double R_tail_out;
    double max_s_abs;
    bool first_return_ok;
    std::string fail_reason;
};

static SliceResult verify_slice(const KS& ks, const std::vector<Node>& nodes, int n_main,
                                const Edge& ed, const SubBox& sb, bool do_first_return) {
    SliceResult res;
    res.ok = false; res.max_s_abs = 1e9; res.R_tail_out = 1e9; res.first_return_ok = !do_first_return;

    const Node& src = nodes[ed.src];
    const Node& tgt0 = nodes[ed.targets[0]];
    const Node& sec_tgt = nodes[tgt0.sec_owner];
    const Node& sec0 = nodes[0]; // global section Sigma_0

    // Exact initial coordinate intervals z_iv[2..N-1] and exact section projection alpha_t, alpha_x!
    VecI z_iv;
    z_iv[0] = Ival(0.0); z_iv[1] = Ival(0.0);
    z_iv[2] = Ival(sb.u_lo, sb.u_hi);
    z_iv[3] = Ival(sb.s0_lo, sb.s0_hi);
    z_iv[4] = Ival(sb.s1_lo, sb.s1_hi);
    for (int j = 5; j < N_DIM; ++j) z_iv[j] = Ival(-1.0, 1.0);
    Ival alpha_t, alpha_x;
    compute_section_alpha(src, z_iv, alpha_t, alpha_x);

    double u_mid  = z_iv[2].mid(), u_rad  = z_iv[2].rad();
    double s0_mid = z_iv[3].mid(), s0_rad = z_iv[3].rad();
    double s1_mid = z_iv[4].mid(), s1_rad = z_iv[4].rad();

    KS::State st;
    VecI x_iv;
    for (int i = 0; i < N_DIM; ++i) {
        x_iv[i] = Ival(src.u[i]) + smul(u_mid, Ival(src.U[i][2]))
                + smul(s0_mid, Ival(src.U[i][3])) + smul(s1_mid, Ival(src.U[i][4]));
        st.x[i] = x_iv[i].mid();
    }
    st.C = src.U;
    for (int i = 0; i < N_DIM; ++i)
        for (int j = 0; j < N_DIM; ++j) st.Q[i][j] = (i == j) ? 1.0 : 0.0;
    st.r0[0] = alpha_t;
    st.r0[1] = alpha_x;
    st.r0[2] = Ival(-u_rad, u_rad);
    st.r0[3] = Ival(-s0_rad, s0_rad);
    st.r0[4] = Ival(-s1_rad, s1_rad);
    for (int j = 5; j < N_DIM; ++j) st.r0[j] = Ival(-1.0, 1.0);
    for (int i = 0; i < N_DIM; ++i) st.r[i] = x_iv[i] - Ival(st.x[i]);
    st.R_tail = src.R_tail;

    // Determine hop role for Check 3 (first-return verification):
    // 0 = leaving Sigma_0, 1 = interior, 2 = arriving at Sigma_0
    int hop_role = (src.main_id >= 0) ? 0 : ((tgt0.main_id >= 0) ? 2 : 1);
    const double T_LOC = 0.25;
    const double TH_LOC = 0.05;
    bool fr_ok = true;

    double T_start = ed.T - 0.08;
    int n_pre = (int)std::round(T_start / H_STEP);
    double h_ex = T_start / n_pre;
    double t_arr_cut = ed.T - 0.09 - T_LOC;

    VecI Y_loc_hull = st.box(); double R_loc_hull = st.R_tail;
    VecI Y_arr_hull; double R_arr_hull = 0.0; bool arr_init = false;
    // Batch 20 steps into a block hull for fast rigorous Check 3 (falls back to per-step if needed!)
    std::vector<VecI> blk_steps; blk_steps.reserve(20);
    auto flush_blk = [&]() {
        if (blk_steps.empty() || !fr_ok) { blk_steps.clear(); return; }
        VecI bh = blk_steps[0];
        for (size_t k = 1; k < blk_steps.size(); ++k)
            for (int i = 0; i < N_DIM; ++i) bh[i] = hull(bh[i], blk_steps[k][i]);
        if (!check_o2_disjoint_all_main(ks, bh, nodes, n_main, false)) {
            for (const auto& yv : blk_steps) {
                if (!check_o2_disjoint_all_main(ks, yv, nodes, n_main, false)) { fr_ok = false; break; }
            }
        }
        blk_steps.clear();
    };

    for (int s = 0; s < n_pre; ++s) {
        VecI Ys; double Rs = 0.0;
        if (!ks.step(st, h_ex, &Ys, &Rs)) {
            res.fail_reason = "int_fail_pre_" + std::to_string(s);
            return res;
        }
        if (do_first_return && fr_ok) {
            double t_step_lo = s * h_ex;
            if (hop_role == 0) {
                if (t_step_lo < T_LOC) {
                    for (int i = 0; i < N_DIM; ++i) Y_loc_hull[i] = hull(Y_loc_hull[i], Ys[i]);
                    R_loc_hull = std::max(R_loc_hull, Rs);
                } else {
                    blk_steps.push_back(Ys);
                    if (blk_steps.size() >= 20) flush_blk();
                }
            } else if (hop_role == 1) {
                blk_steps.push_back(Ys);
                if (blk_steps.size() >= 20) flush_blk();
            } else { // hop_role == 2
                if (t_step_lo < t_arr_cut) {
                    blk_steps.push_back(Ys);
                    if (blk_steps.size() >= 20) flush_blk();
                } else {
                    flush_blk();
                    if (!arr_init) { Y_arr_hull = Ys; R_arr_hull = Rs; arr_init = true; }
                    else {
                        for (int i = 0; i < N_DIM; ++i) Y_arr_hull[i] = hull(Y_arr_hull[i], Ys[i]);
                        R_arr_hull = std::max(R_arr_hull, Rs);
                    }
                }
            }
        }
    }
    flush_blk();

    int n_scan = (int)std::ceil(0.16 / h_ex) + 2;
    std::vector<KS::State> states(n_scan + 1);
    std::vector<VecI> Y_steps(n_scan);
    std::vector<double> R_steps(n_scan);
    std::vector<double> times(n_scan + 1);
    states[0] = st; times[0] = T_start;
    for (int s = 0; s < n_scan; ++s) {
        VecI Ys; double Rs = 0.0;
        if (!ks.step(st, h_ex, &Ys, &Rs)) {
            res.fail_reason = "int_fail_scan_" + std::to_string(s);
            return res;
        }
        Y_steps[s] = Ys; R_steps[s] = Rs;
        states[s + 1] = st; times[s + 1] = T_start + (s + 1) * h_ex;
    }

    // Locate best grid index s_best closest to sec_tgt hyperplane
    int s_best = n_scan / 2;
    double best_dt_est = 1e9;
    double th_best = ed.th;
    for (int s = 2; s <= n_scan - 2; ++s) {
        VecI x_pt; for (int i = 0; i < N_DIM; ++i) x_pt[i] = Ival(states[s].x[i]);
        VecI xr = apply_o2_vec(ks, x_pt, ed.use_R, Ival(ed.th));
        VecI df; for (int i = 0; i < N_DIM; ++i) df[i] = xr[i] - sec_tgt.u_sec_iv[i];
        double g1 = idot(df, sec_tgt.et_sec_iv).mid();
        double g2 = idot(df, sec_tgt.ex_sec_iv).mid();
        VecI nl, fpt; ks.nonlin(xr, nl);
        for (int k = 1; k <= M_MODES; ++k) {
            fpt[2*(k-1)]   = ks.lam[k] * xr[2*(k-1)]   + nl[2*(k-1)];
            fpt[2*(k-1)+1] = ks.lam[k] * xr[2*(k-1)+1] + nl[2*(k-1)+1];
        }
        VecI dxpt = ks_dx_iv(ks, xr);
        double a = idot(fpt, sec_tgt.et_sec_iv).mid(), b = idot(dxpt, sec_tgt.et_sec_iv).mid();
        double c = idot(fpt, sec_tgt.ex_sec_iv).mid(), d = idot(dxpt, sec_tgt.ex_sec_iv).mid();
        double det = a*d - b*c;
        if (std::abs(det) < 1e-12) continue;
        double dt_est  = -(d*g1 - b*g2) / det;
        double dth_est = -(-c*g1 + a*g2) / det;
        if (std::abs(dt_est) < best_dt_est) {
            best_dt_est = std::abs(dt_est);
            s_best = s;
            th_best = ed.th + dth_est;
        }
    }

    double T_mid = times[s_best];
    KS::State st_mid_base = states[s_best];
    apply_o2_state(ks, st_mid_base, ed.use_R, th_best);
    // Compute g1_0, g2_0 column-by-column (no wrapping of C*r0 + Q*r!)
    VecI x_diff_sec;
    for (int i = 0; i < N_DIM; ++i) x_diff_sec[i] = Ival(st_mid_base.x[i]) - sec_tgt.u_sec_iv[i];
    Ival g1_0 = idot(x_diff_sec, sec_tgt.et_sec_iv);
    Ival g2_0 = idot(x_diff_sec, sec_tgt.ex_sec_iv);
    for (int j = 0; j < N_DIM; ++j) {
        if (!st_mid_base.r0[j].is_zero()) {
            VecI colC; for (int i = 0; i < N_DIM; ++i) colC[i] = Ival(st_mid_base.C[i][j]);
            g1_0 += idot(colC, sec_tgt.et_sec_iv) * st_mid_base.r0[j];
            g2_0 += idot(colC, sec_tgt.ex_sec_iv) * st_mid_base.r0[j];
        }
        if (!st_mid_base.r[j].is_zero()) {
            VecI colQ; for (int i = 0; i < N_DIM; ++i) colQ[i] = Ival(st_mid_base.Q[i][j]);
            g1_0 += idot(colQ, sec_tgt.et_sec_iv) * st_mid_base.r[j];
            g2_0 += idot(colQ, sec_tgt.ex_sec_iv) * st_mid_base.r[j];
        }
    }

    // Estimate point Jacobian at st_mid_base.x to size tight Krawczyk trial boxes (dt_box, dth_box)!
    VecI x_pt_mid; for (int i = 0; i < N_DIM; ++i) x_pt_mid[i] = Ival(st_mid_base.x[i]);
    VecI nl_pt, F_pt; ks.nonlin(x_pt_mid, nl_pt);
    for (int k = 1; k <= M_MODES; ++k) for (int c = 0; c < 2; ++c) {
        int idx = 2*(k-1) + c;
        F_pt[idx] = ks.lam[k] * x_pt_mid[idx] + nl_pt[idx];
    }
    VecI dx_pt = ks_dx_iv(ks, x_pt_mid);
    double j00_m = idot(F_pt, sec_tgt.et_sec_iv).mid(), j01_m = idot(dx_pt, sec_tgt.et_sec_iv).mid();
    double j10_m = idot(F_pt, sec_tgt.ex_sec_iv).mid(), j11_m = idot(dx_pt, sec_tgt.ex_sec_iv).mid();
    double dm_m = j00_m * j11_m - j01_m * j10_m;
    if (std::abs(dm_m) < 1e-12) { res.fail_reason = "singular_J_mid"; return res; }
    std::fesetround(FE_TONEAREST);
    double p00_m = j11_m / dm_m, p01_m = -j01_m / dm_m, p10_m = -j10_m / dm_m, p11_m = j00_m / dm_m;
    init_rounding_upward();
    Ival dt_lin  = -(smul(p00_m, g1_0) + smul(p01_m, g2_0));
    Ival dth_lin = -(smul(p10_m, g1_0) + smul(p11_m, g2_0));

    bool kraw_ok = false;
    Ival dt_cur(0.0), dth_cur(0.0);
    for (double mult : {1.3, 1.8, 2.8, 5.0}) {
        double dt_rad  = add_up(mul_up(dt_lin.abs_max(),  mult), 2e-4);
        double dth_rad = add_up(mul_up(dth_lin.abs_max(), mult), 2e-4);
        Ival dt_box(-dt_rad, dt_rad), dth_box(-dth_rad, dth_rad);
        double t_need_lo = add_dn(T_mid, dt_box.lo), t_need_hi = add_up(T_mid, dt_box.hi);
        if (t_need_lo < times[0] || t_need_hi > times[n_scan]) continue;
        int s_lo = n_scan - 1, s_hi = 0;
        for (int s = 0; s < n_scan; ++s) {
            if (times[s + 1] >= t_need_lo && times[s] <= t_need_hi) {
                s_lo = std::min(s_lo, s); s_hi = std::max(s_hi, s);
            }
        }
        if (s_lo > s_hi) continue;
        VecI Z_hull = Y_steps[s_lo]; double R_hull = R_steps[s_lo];
        for (int s = s_lo + 1; s <= s_hi; ++s) {
            for (int i = 0; i < N_DIM; ++i) Z_hull[i] = hull(Z_hull[i], Y_steps[s][i]);
            R_hull = std::max(R_hull, R_steps[s]);
        }
        VecI Z_rot = apply_o2_vec(ks, Z_hull, ed.use_R, Ival(th_best));
        VecI W = apply_o2_vec(ks, Z_rot, false, dth_box);
        VecI nlW, FW; ks.nonlin(W, nlW);
        std::array<double, M_MODES+1> tbW; ks.bound_tau(W, R_hull, tbW);
        for (int k = 1; k <= M_MODES; ++k) for (int c = 0; c < 2; ++c) {
            int idx = 2*(k-1) + c;
            FW[idx] = ks.lam[k] * W[idx] + nlW[idx] + Ival(-tbW[k], tbW[k]);
        }
        VecI dxW = ks_dx_iv(ks, W);
        Ival J00 = idot(FW, sec_tgt.et_sec_iv), J01 = idot(dxW, sec_tgt.et_sec_iv);
        Ival J10 = idot(FW, sec_tgt.ex_sec_iv), J11 = idot(dxW, sec_tgt.ex_sec_iv);
        Ival detJ = J00 * J11 - J01 * J10;
        if (detJ.lo <= 0.0 && detJ.hi >= 0.0) continue;
        std::fesetround(FE_TONEAREST);
        double a00 = 0.5*(J00.lo+J00.hi), a01 = 0.5*(J01.lo+J01.hi);
        double a10 = 0.5*(J10.lo+J10.hi), a11 = 0.5*(J11.lo+J11.hi);
        double dm = a00*a11 - a01*a10;
        double p00 = a11/dm, p01 = -a01/dm, p10 = -a10/dm, p11 = a00/dm;
        init_rounding_upward();
        Ival M00 = Ival(1.0) - (smul(p00, J00) + smul(p01, J10));
        Ival M01 = -(smul(p00, J01) + smul(p01, J11));
        Ival M10 = -(smul(p10, J00) + smul(p11, J10));
        Ival M11 = Ival(1.0) - (smul(p10, J01) + smul(p11, J11));
        Ival k0 = -(smul(p00, g1_0) + smul(p01, g2_0)) + M00 * dt_box + M01 * dth_box;
        Ival k1 = -(smul(p10, g1_0) + smul(p11, g2_0)) + M10 * dt_box + M11 * dth_box;
        if (dt_box.contains_strict(k0) && dth_box.contains_strict(k1)) {
            kraw_ok = true; dt_cur = k0; dth_cur = k1;
            for (int it = 0; it < 2; ++it) {
                Ival nk0 = -(smul(p00, g1_0) + smul(p01, g2_0)) + M00 * dt_cur + M01 * dth_cur;
                Ival nk1 = -(smul(p10, g1_0) + smul(p11, g2_0)) + M10 * dt_cur + M11 * dth_cur;
                if (dt_cur.contains_strict(nk0) && dth_cur.contains_strict(nk1)) { dt_cur = nk0; dth_cur = nk1; }
            }
            break;
        }
    }
    if (!kraw_ok) {
        res.fail_reason = "krawczyk_fail(dt=" + std::to_string(dt_lin.abs_max()) + ",dth=" + std::to_string(dth_lin.abs_max()) + ")";
        return res;
    }

    res.T_iv  = Ival(T_mid) + dt_cur;
    res.th_iv = Ival(th_best) + dth_cur;

    // Locate tight scan range [s_tlo..s_thi] covering res.T_iv completely!
    int s_tlo = n_scan - 1, s_thi = 0;
    for (int s = 0; s < n_scan; ++s) {
        if (times[s + 1] >= res.T_iv.lo && times[s] <= res.T_iv.hi) {
            s_tlo = std::min(s_tlo, s); s_thi = std::max(s_thi, s);
        }
    }
    double R_tight = R_steps[s_tlo];
    for (int s = s_tlo + 1; s <= s_thi; ++s) R_tight = std::max(R_tight, R_steps[s]);

    // Finish Check 3 (First-Return) on scan steps and local leaving/arriving hulls!
    if (do_first_return && fr_ok) {
        if (hop_role == 0) {
            VecI sh = Y_steps[0];
            for (int s = 1; s <= s_thi; ++s) for (int i = 0; i < N_DIM; ++i) sh[i] = hull(sh[i], Y_steps[s][i]);
            if (!check_o2_disjoint_all_main(ks, sh, nodes, n_main, false)) fr_ok = false;
            if (fr_ok && !check_local_transversality(ks, Y_loc_hull, R_loc_hull, sec0, false, Ival(-TH_LOC, TH_LOC)))
                { fr_ok = false; res.fail_reason = "fr_h0_transv"; }
            if (fr_ok && !check_o2_disjoint_all_main(ks, Y_loc_hull, nodes, n_main, true, TH_LOC))
                { fr_ok = false; res.fail_reason = "fr_h0_loc_far"; }
        } else if (hop_role == 1) {
            VecI sh = Y_steps[0];
            for (int s = 1; s <= s_thi; ++s) for (int i = 0; i < N_DIM; ++i) sh[i] = hull(sh[i], Y_steps[s][i]);
            if (!check_o2_disjoint_all_main(ks, sh, nodes, n_main, false)) { fr_ok = false; res.fail_reason = "fr_h1_scan"; }
        } else { // hop_role == 2
            for (int s = 0; s <= s_thi; ++s) {
                if (!arr_init) { Y_arr_hull = Y_steps[s]; R_arr_hull = R_steps[s]; arr_init = true; }
                else {
                    for (int i = 0; i < N_DIM; ++i) Y_arr_hull[i] = hull(Y_arr_hull[i], Y_steps[s][i]);
                    R_arr_hull = std::max(R_arr_hull, R_steps[s]);
                }
            }
            if (!(t_arr_cut <= res.T_iv.lo)) { fr_ok = false; res.fail_reason = "fr_h2_cut"; }
            if (fr_ok && !check_local_transversality(ks, Y_arr_hull, R_arr_hull, sec0, ed.use_R, res.th_iv + Ival(-TH_LOC, TH_LOC)))
                { fr_ok = false; res.fail_reason = "fr_h2_transv"; }
            if (fr_ok) {
                VecI Y_arr_rot = apply_o2_vec(ks, Y_arr_hull, ed.use_R, res.th_iv);
                if (!check_o2_disjoint_all_main(ks, Y_arr_rot, nodes, n_main, true, TH_LOC))
                    { fr_ok = false; res.fail_reason = "fr_h2_arr_far"; }
            }
        }
    }
    res.first_return_ok = fr_ok;

    // -------------------------------------------------------------------------
    // EXACT STEP-BY-STEP ORDER-P TAYLOR COLUMN-PROPAGATED SECTION PROJECTION!
    // For every u in the slice, t_*(u) lies in [times[s], times[s+1]] for some
    // s in [s_tlo, s_thi], so tau = t_*(u) - times[s] in tau_iv subset [0, h_ex].
    // Using ks.interval_step_cols preserves 100% of the inertial-manifold
    // cancellation on all 20 modes and takes the rigorous hull over s in [s_tlo, s_thi]!
    // -------------------------------------------------------------------------
    res.z_outs.assign(ed.targets.size(), VecI{});
    bool z_init = false;
    for (int s = s_tlo; s <= s_thi; ++s) {
        double tau_lo = std::max(0.0, sub_dn(res.T_iv.lo, times[s]));
        double tau_hi = std::min(h_ex, sub_up(res.T_iv.hi, times[s]));
        if (tau_lo > tau_hi) continue;
        Ival tau_iv(tau_lo, tau_hi);

        KS::State st_s = states[s];
        apply_o2_state(ks, st_s, ed.use_R, th_best);
        VecI Y_s_rot = apply_o2_vec(ks, Y_steps[s], ed.use_R, Ival(th_best));
        VecI W_s = apply_o2_vec(ks, Y_s_rot, false, dth_cur);

        VecI F0_iv, rem_pt_iv;
        MatI C_prop, Q_prop;
        if (!ks.interval_step_cols(st_s, h_ex, tau_iv, Y_s_rot, R_steps[s], F0_iv, rem_pt_iv, C_prop, Q_prop)) {
            res.fail_reason = "interval_step_cols_fail";
            return res;
        }
        VecI x0_iv; for (int i = 0; i < N_DIM; ++i) x0_iv[i] = Ival(st_s.x[i]);
        VecI dx0_iv = ks_dx_iv(ks, x0_iv);
        VecI dxW_iv = ks_dx_iv(ks, W_s);
        VecI rem_tiny;
        for (int i = 0; i < N_DIM; ++i)
            rem_tiny[i] = rem_pt_iv[i] + dth_cur * (dxW_iv[i] - dx0_iv[i]);

        // Exact 2x2 Jacobian J0 = [[<F0,et>, <dx0,et>], [<F0,ex>, <dx0,ex>]] and rigorous inverse P0!
        Ival J0_00 = idot(F0_iv, sec_tgt.et_sec_iv), J0_01 = idot(dx0_iv, sec_tgt.et_sec_iv);
        Ival J0_10 = idot(F0_iv, sec_tgt.ex_sec_iv), J0_11 = idot(dx0_iv, sec_tgt.ex_sec_iv);
        Ival det0 = J0_00 * J0_11 - J0_01 * J0_10;
        if (det0.lo <= 0.0 && det0.hi >= 0.0) { res.fail_reason = "det0_zero"; return res; }
        Ival P0_00 =  J0_11 / det0, P0_01 = -J0_01 / det0;
        Ival P0_10 = -J0_10 / det0, P0_11 =  J0_00 / det0;

        VecI x_sec_diff; for (int i = 0; i < N_DIM; ++i) x_sec_diff[i] = x0_iv[i] - sec_tgt.u_sec_iv[i];
        Ival gx_0 = idot(x_sec_diff, sec_tgt.et_sec_iv), gx_1 = idot(x_sec_diff, sec_tgt.ex_sec_iv);
        Ival ct_x = P0_00 * gx_0 + P0_01 * gx_1;
        Ival cx_x = P0_10 * gx_0 + P0_11 * gx_1;

        Ival gr_0 = idot(rem_tiny, sec_tgt.et_sec_iv), gr_1 = idot(rem_tiny, sec_tgt.ex_sec_iv);
        Ival ct_r = P0_00 * gr_0 + P0_01 * gr_1;
        Ival cx_r = P0_10 * gr_0 + P0_11 * gr_1;

        std::array<Ival, N_DIM> ct_C, cx_C, ct_Q, cx_Q;
        for (int j = 0; j < N_DIM; ++j) {
            if (!st_s.r0[j].is_zero()) {
                VecI colC; for (int i = 0; i < N_DIM; ++i) colC[i] = C_prop[i][j];
                Ival g0 = idot(colC, sec_tgt.et_sec_iv), g1 = idot(colC, sec_tgt.ex_sec_iv);
                ct_C[j] = P0_00 * g0 + P0_01 * g1;
                cx_C[j] = P0_10 * g0 + P0_11 * g1;
            }
            if (!st_s.r[j].is_zero()) {
                VecI colQ; for (int i = 0; i < N_DIM; ++i) colQ[i] = Q_prop[i][j];
                Ival g0 = idot(colQ, sec_tgt.et_sec_iv), g1 = idot(colQ, sec_tgt.ex_sec_iv);
                ct_Q[j] = P0_00 * g0 + P0_01 * g1;
                cx_Q[j] = P0_10 * g0 + P0_11 * g1;
            }
        }

        for (size_t ti = 0; ti < ed.targets.size(); ++ti) {
            const Node& tgt = nodes[ed.targets[ti]];
            VecI z_F0  = tgt.Uinv.apply(F0_iv);
            VecI z_dx0 = tgt.Uinv.apply(dx0_iv);
            VecI x_diff; for (int i = 0; i < N_DIM; ++i) x_diff[i] = x0_iv[i] - Ival(tgt.u[i]);
            VecI zx = tgt.Uinv.apply(x_diff);
            VecI z_rem = tgt.Uinv.apply(rem_tiny);
            VecI z_out;
            for (int i = 0; i < N_DIM; ++i)
                z_out[i] = (zx[i] - ct_x * z_F0[i] - cx_x * z_dx0[i])
                         + (z_rem[i] - ct_r * z_F0[i] - cx_r * z_dx0[i]);
            for (int j = 0; j < N_DIM; ++j) {
                if (!st_s.r0[j].is_zero()) {
                    VecI colC; for (int i = 0; i < N_DIM; ++i) colC[i] = C_prop[i][j];
                    VecI zC = tgt.Uinv.apply(colC);
                    for (int i = 0; i < N_DIM; ++i)
                        z_out[i] += (zC[i] - ct_C[j] * z_F0[i] - cx_C[j] * z_dx0[i]) * st_s.r0[j];
                }
                if (!st_s.r[j].is_zero()) {
                    VecI colQ; for (int i = 0; i < N_DIM; ++i) colQ[i] = Q_prop[i][j];
                    VecI zQ = tgt.Uinv.apply(colQ);
                    for (int i = 0; i < N_DIM; ++i)
                        z_out[i] += (zQ[i] - ct_Q[j] * z_F0[i] - cx_Q[j] * z_dx0[i]) * st_s.r[j];
                }
            }
            if (!z_init) res.z_outs[ti] = z_out;
            else for (int i = 0; i < N_DIM; ++i) res.z_outs[ti][i] = hull(res.z_outs[ti][i], z_out[i]);
        }
        z_init = true;
    }
    if (!z_init) { res.fail_reason = "empty_scan_hull"; return res; }
    double worst_s = 0.0;
    for (size_t ti = 0; ti < ed.targets.size(); ++ti)
        for (int i = 3; i < N_DIM; ++i) worst_s = std::max(worst_s, res.z_outs[ti][i].abs_max());

    res.R_tail_out = R_tight;
    res.max_s_abs = worst_s;
    res.ok = true;
    return res;
}

struct TaskResult {
    bool pass;
    bool fr_ok;
    double max_s;
    double max_tail;
    Ival T_hull, th_hull;
    std::vector<Ival> u_hull; // per target
    int n_evals;
    std::string fail_msg;
};

static TaskResult run_adaptive_task(const KS& ks, const std::vector<Node>& nodes, int n_main,
                                    const Edge& ed, const SubBox& sb, int mode, int depth) {
    // mode: 0 = interior slice, 1 = left face (u=-1), 2 = right face (u=+1)
    auto sr = verify_slice(ks, nodes, n_main, ed, sb, mode == 0);
    bool good = sr.ok && sr.first_return_ok;
    if (good) {
        for (size_t ti = 0; ti < ed.targets.size(); ++ti) {
            const Node& tgt = nodes[ed.targets[ti]];
            double mxs = 0.0;
            for (int i = 3; i < N_DIM; ++i) mxs = std::max(mxs, sr.z_outs[ti][i].abs_max());
            if (!(mxs < 1.0 && sr.R_tail_out < tgt.R_tail)) { good = false; break; }
            if (mode != 0) {
                // Exit face must strictly stay outside [-1, +1] for each target!
                Ival zu = sr.z_outs[ti][2];
                if (!(zu.hi < -1.0 || zu.lo > 1.0)) { good = false; break; }
            }
        }
    }
    if (good) {
        TaskResult tr;
        tr.pass = true; tr.fr_ok = sr.first_return_ok;
        tr.max_s = sr.max_s_abs; tr.max_tail = sr.R_tail_out;
        tr.T_hull = sr.T_iv; tr.th_hull = sr.th_iv;
        tr.u_hull.resize(ed.targets.size());
        for (size_t ti = 0; ti < ed.targets.size(); ++ti) tr.u_hull[ti] = sr.z_outs[ti][2];
        tr.n_evals = 1;
        return tr;
    }
    if (depth >= 4) {
        TaskResult tr;
        tr.pass = false; tr.fr_ok = sr.first_return_ok;
        tr.max_s = sr.max_s_abs; tr.max_tail = sr.R_tail_out;
        tr.T_hull = sr.T_iv; tr.th_hull = sr.th_iv;
        tr.u_hull.assign(ed.targets.size(), Ival(0.0));
        if (sr.ok) for (size_t ti = 0; ti < ed.targets.size(); ++ti) tr.u_hull[ti] = sr.z_outs[ti][2];
        tr.n_evals = 1;
        tr.fail_msg = !sr.ok ? sr.fail_reason : (!sr.first_return_ok ? (sr.fail_reason.empty() ? "fr_step_fail" : sr.fail_reason) : "bound_fail");
        return tr;
    }
    // Bisect the widest active coordinate among (u, s0, s1)
    const Node& src = nodes[ed.src];
    double du  = (sb.u_hi  - sb.u_lo)  * 1.0; // relative
    double ds0 = (sb.s0_hi - sb.s0_lo) * src.col_norm_s0;
    double ds1 = (sb.s1_hi - sb.s1_lo) * src.col_norm_s1;
    double du_phys = 0.0;
    if (mode == 0 && du > 0.0) {
        double un = 0.0; for (int i = 0; i < N_DIM; ++i) un += src.U[i][2]*src.U[i][2];
        du_phys = du * std::sqrt(un);
    }
    SubBox b1 = sb, b2 = sb;
    if (ds0 >= du_phys && ds0 >= ds1 && sb.s0_hi > sb.s0_lo) {
        double m = 0.5 * (sb.s0_lo + sb.s0_hi); b1.s0_hi = m; b2.s0_lo = m;
    } else if (du_phys >= ds1 && mode == 0 && sb.u_hi > sb.u_lo) {
        double m = 0.5 * (sb.u_lo + sb.u_hi); b1.u_hi = m; b2.u_lo = m;
    } else {
        double m = 0.5 * (sb.s1_lo + sb.s1_hi); b1.s1_hi = m; b2.s1_lo = m;
    }
    auto r1 = run_adaptive_task(ks, nodes, n_main, ed, b1, mode, depth + 1);
    auto r2 = run_adaptive_task(ks, nodes, n_main, ed, b2, mode, depth + 1);
    TaskResult tr;
    tr.pass = r1.pass && r2.pass;
    tr.fr_ok = r1.fr_ok && r2.fr_ok;
    tr.max_s = std::max(r1.max_s, r2.max_s);
    tr.max_tail = std::max(r1.max_tail, r2.max_tail);
    tr.T_hull = hull(r1.T_hull, r2.T_hull);
    tr.th_hull = hull(r1.th_hull, r2.th_hull);
    tr.u_hull.resize(ed.targets.size());
    for (size_t ti = 0; ti < ed.targets.size(); ++ti)
        tr.u_hull[ti] = hull(r1.u_hull[ti], r2.u_hull[ti]);
    tr.n_evals = r1.n_evals + r2.n_evals;
    tr.fail_msg = r1.pass ? r2.fail_msg : r1.fail_msg;
    return tr;
}

int main() {
    auto t_global = std::chrono::steady_clock::now();
    setvbuf(stdout, nullptr, _IONBF, 0);
    printf("===========================================================================\n");
    printf("  RIGOROUS INFINITE-DIMENSIONAL CAP OF CHAOS FOR KS EQUATION AT L = 22\n");
    printf("===========================================================================\n");
    printf("Parameters: M=%d (N=%d real modes), Taylor P=%d, h=%.4f, nu=%.2f, threads=%d\n",
           M_MODES, N_DIM, P_ORD, H_STEP, NU_TAIL, omp_get_max_threads());
    verify_rounding_mode();

    // -------------------------------------------------------------------------
    // 0) Load cert_38.txt and build exact sections & rigorous matrix inverses
    // -------------------------------------------------------------------------
    std::ifstream in("cert_38.txt");
    if (!in) { std::fprintf(stderr, "FATAL: Cannot open cert_38.txt\n"); return 1; }
    int M_file = 0; size_t n_nodes = 0, n_edges = 0;
    in >> M_file >> n_nodes >> n_edges;
    if (M_file != M_MODES) { std::fprintf(stderr, "FATAL: M mismatch (%d vs %d)\n", M_file, M_MODES); return 1; }

    KS ks(NU_TAIL);
    std::vector<Node> nodes(n_nodes);
    std::map<std::string, int> name_to_id;
    int n_main = 0;
    for (size_t id = 0; id < n_nodes; ++id) {
        auto& nd = nodes[id];
        in >> nd.name >> nd.main_id >> nd.R_tail;
        if (nd.main_id >= 0) n_main++;
        name_to_id[nd.name] = (int)id;
        for (int i = 0; i < N_DIM; ++i) in >> nd.u[i];
        for (int i = 0; i < N_DIM; ++i) for (int j = 0; j < N_DIM; ++j) in >> nd.U[i][j];
        nd.Uinv = RigorousMatInv(nd.U);
        if (!nd.Uinv.ok) { std::fprintf(stderr, "FATAL: RigorousMatInv failed for %s\n", nd.name.c_str()); return 1; }
        double n0 = 0.0, n1 = 0.0;
        for (int i = 0; i < N_DIM; ++i) { n0 += nd.U[i][3]*nd.U[i][3]; n1 += nd.U[i][4]*nd.U[i][4]; }
        nd.col_norm_s0 = std::sqrt(n0);
        nd.col_norm_s1 = std::sqrt(n1);
    }
    std::vector<Edge> edges(n_edges);
    for (size_t e = 0; e < n_edges; ++e) {
        int ur = 0; size_t nt = 0;
        in >> edges[e].src >> ur >> edges[e].T >> edges[e].th >> nt;
        edges[e].use_R = (ur != 0);
        edges[e].targets.resize(nt);
        for (size_t j = 0; j < nt; ++j) in >> edges[e].targets[j];
    }

    // Assign exact shared section owners and verify bitwise identity of section normals (cols 0, 1)
    for (size_t id = 0; id < n_nodes; ++id) {
        auto& nd = nodes[id];
        if (nd.main_id >= 0) nd.sec_owner = 0;
        else if (nd.name == "K0H_1") nd.sec_owner = name_to_id.at("A0_A0_h1");
        else if (nd.name == "K1H_1") nd.sec_owner = name_to_id.at("A1_A1_h1");
        else nd.sec_owner = (int)id;

        const Node& owner = nodes[nd.sec_owner];
        for (int i = 0; i < N_DIM; ++i) {
            if (nd.U[i][0] != owner.U[i][0] || nd.U[i][1] != owner.U[i][1]) {
                std::fprintf(stderr, "FATAL: Section normal mismatch on %s vs %s\n", nd.name.c_str(), owner.name.c_str());
                return 1;
            }
            nd.u_sec_iv[i]  = Ival(owner.u[i]);
            nd.et_sec_iv[i] = Ival(owner.U[i][0]);
            nd.ex_sec_iv[i] = Ival(owner.U[i][1]);
        }
        Ival g00 = idot(nd.et_sec_iv, nd.et_sec_iv), g01 = idot(nd.ex_sec_iv, nd.et_sec_iv);
        Ival g10 = idot(nd.et_sec_iv, nd.ex_sec_iv), g11 = idot(nd.ex_sec_iv, nd.ex_sec_iv);
        Ival gdet = g00 * g11 - g01 * g10;
        if (!(gdet.lo > 0.0)) { std::fprintf(stderr, "FATAL: Section Gram singular on %s\n", nd.name.c_str()); return 1; }
        nd.Ginv00 = g11 / gdet; nd.Ginv01 = -g01 / gdet;
        nd.Ginv10 = -g10 / gdet; nd.Ginv11 = g00 / gdet;

        VecI z_full; z_full[0] = Ival(0.0); z_full[1] = Ival(0.0);
        for (int j = 2; j < N_DIM; ++j) z_full[j] = Ival(-1.0, 1.0);
        Ival at, ax; compute_section_alpha(nd, z_full, at, ax);
        for (int i = 0; i < N_DIM; ++i) {
            Ival s = Ival(nd.u[i]) + at * nd.et_sec_iv[i] + ax * nd.ex_sec_iv[i];
            for (int j = 2; j < N_DIM; ++j) s += smul(nd.U[i][j], Ival(-1.0, 1.0));
            nd.full_box[i] = s;
        }
        for (int k = 0; k < 8; ++k) {
            Ival rk = sqr(nd.full_box[2*k]) + sqr(nd.full_box[2*k+1]);
            nd.inv_c[k] = Ival(sqrt_dn(rk.lo), sqrt_up(rk.hi));
        }
    }
    printf("Loaded %zu nodes, %zu hop-maps. All %zu RigorousMatInv & exact shared sections verified.\n\n",
           n_nodes, n_edges, n_nodes);

    // -------------------------------------------------------------------------
    // CHECK 1: Pairwise O(2) Disjointness, Local Injectivity of q_{O(2)}, Branch Disjointness
    // -------------------------------------------------------------------------
    printf("--- CHECK 1: Pairwise O(2) Disjointness & Local Injectivity of q_{O(2)} ---\n");
    bool check1_ok = true;
    // First verify self-injectivity on all n_main boxes (including Rolle transversality |<dx, ex>| > 0 on [-0.05, 0.05]!)
    double min_refl_d = 1e30, min_far_d = 1e30, min_dx_ex = 1e30;
    for (int a = 0; a < n_main; ++a) {
        double d2_r = 0.0, d2_f = 0.0;
        bool okr = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[a].full_box, true, 0.0, 22.0, 512, d2_r);
        bool okf = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[a].full_box, false, 0.05, 21.95, 512, d2_f);
        VecI W = apply_o2_vec(ks, nodes[a].full_box, false, Ival(-0.05, 0.05));
        VecI dxW = ks_dx_iv(ks, W);
        Ival ip = idot(dxW, nodes[0].ex_sec_iv);
        bool okn = (ip.lo > 0.0 || ip.hi < 0.0);
        if (!okr || !okf || !okn) {
            printf("  [FAIL] Self-injectivity failed on %s (r=%d f=%d n=%d)\n", nodes[a].name.c_str(), (int)okr, (int)okf, (int)okn);
            check1_ok = false;
        } else {
            min_refl_d = std::min(min_refl_d, sqrt_dn(d2_r));
            min_far_d  = std::min(min_far_d,  sqrt_dn(d2_f));
            min_dx_ex  = std::min(min_dx_ex,  std::min(std::abs(ip.lo), std::abs(ip.hi)));
        }
    }
    // Helper: exact column-by-column coordinate separation of K_a in K_b's local frame (zero axis-aligned wrapping!)
    // Combined with Rolle's theorem (|<dx(tau_{[-0.05,0.05]} K_a), ex>| > 0 on Sigma_0),
    // K_a cap K_b = empty implies tau_th(K_a) cap K_b = empty for all |th| <= 0.05!
    auto check_same_sec_disjoint = [&](const Node& A, const Node& B, int& sep_coord_out, Ival& sep_iv_out) {
        VecI z_full; z_full[0] = Ival(0.0); z_full[1] = Ival(0.0);
        for (int j = 2; j < N_DIM; ++j) z_full[j] = Ival(-1.0, 1.0);
        Ival atA, axA; compute_section_alpha(A, z_full, atA, axA);
        VecI diff0; for (int i = 0; i < N_DIM; ++i) diff0[i] = Ival(A.u[i]) - Ival(B.u[i]);
        VecI zA = B.Uinv.apply(diff0);
        VecI z_et = B.Uinv.apply(A.et_sec_iv), z_ex = B.Uinv.apply(A.ex_sec_iv);
        for (int i = 0; i < N_DIM; ++i) zA[i] += z_et[i] * atA + z_ex[i] * axA;
        for (int j = 2; j < N_DIM; ++j) {
            VecI colA; for (int i = 0; i < N_DIM; ++i) colA[i] = Ival(A.U[i][j]);
            VecI zc = B.Uinv.apply(colA);
            for (int i = 0; i < N_DIM; ++i) zA[i] += zc[i] * Ival(-1.0, 1.0);
        }
        for (int i = 2; i < N_DIM; ++i) {
            if (zA[i].lo > 1.0 || zA[i].hi < -1.0) {
                sep_coord_out = i; sep_iv_out = zA[i]; return true;
            }
        }
        return false;
    };
    double min_pair_d = 1e30;
    for (int a = 0; a < n_main; ++a) {
        for (int b = a + 1; b < n_main; ++b) {
            double d2_0 = 0.0, d2_1 = 0.0;
            bool ok0 = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[b].full_box, false, 0.0, 22.0, 512, d2_0);
            bool ok1 = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[b].full_box, true,  0.0, 22.0, 512, d2_1);
            if (!ok0 || !ok1) {
                // Check reflection over [0, 22], far rotation over [0.05, 21.95], and exact local section disjointness (Rolle)!
                bool okr = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[b].full_box, true,  0.0,  22.0,  512, d2_1);
                bool okf = check_angle_range_disjoint(ks, nodes[a].full_box, nodes[b].full_box, false, 0.05, 21.95, 512, d2_0);
                int sc = -1; Ival siv(0.0);
                bool okn = check_same_sec_disjoint(nodes[a], nodes[b], sc, siv)
                        || check_same_sec_disjoint(nodes[b], nodes[a], sc, siv);
                if (okr && okf && okn) {
                    ok0 = true; ok1 = true;
                    // Compute exact lower bound on ||u - v||_2 at theta = 0 via |(U_tgt^{-1})_{sc,:} (u-v)| <= ||row_sc||_2 ||u-v||_2
                    const Node& Bref = check_same_sec_disjoint(nodes[a], nodes[b], sc, siv) ? nodes[b] : nodes[a];
                    double row_norm2 = 0.0;
                    for (int j = 0; j < N_DIM; ++j) {
                        double col_inf = 0.0;
                        for (int i = 0; i < N_DIM; ++i) col_inf = std::max(col_inf, std::abs(Bref.Uinv.Pinv[i][j]));
                        double err = mul_up(Bref.Uinv.factor, col_inf);
                        double rj = add_up(std::abs(Bref.Uinv.Pinv[sc][j]), err);
                        row_norm2 = add_up(row_norm2, mul_up(rj, rj));
                    }
                    double gap_coord = (siv.lo > 1.0) ? sub_dn(siv.lo, 1.0) : sub_dn(-1.0, siv.hi);
                    double sec_d_lb = div_dn(gap_coord, sqrt_up(row_norm2));
                    printf("  Exact Sigma_0+Rolle O(2)-disjointness (%s vs %s): far d>=%.6f, refl d>=%.6f, coord %d in [%+.4f,%+.4f] vs [-1,+1], d_Sigma0>=%.3e -> [PASS]\n",
                           nodes[a].name.c_str(), nodes[b].name.c_str(), sqrt_dn(d2_0), sqrt_dn(d2_1), sc, siv.lo, siv.hi, sec_d_lb);
                }
            }
            if (!ok0 || !ok1) {
                printf("  [FAIL] O(2) overlap between %s and %s!\n", nodes[a].name.c_str(), nodes[b].name.c_str());
                check1_ok = false;
            } else {
                min_pair_d = std::min(min_pair_d, sqrt_dn(std::min(d2_0, d2_1)));
            }
        }
    }
    // Branch target pairwise disjointness (A0_A0_h1 vs K0H_1, A1_A1_h1 vs K1H_1)
    // Compute U_A^{-1}(y - u_A) column-by-column to avoid axis-aligned wrapping!
    auto check_branch_disj = [&](const std::string& n1, const std::string& n2) {
        const Node& A = nodes[name_to_id.at(n1)];
        const Node& B = nodes[name_to_id.at(n2)];
        VecI z_full; z_full[0] = Ival(0.0); z_full[1] = Ival(0.0);
        for (int j = 2; j < N_DIM; ++j) z_full[j] = Ival(-1.0, 1.0);
        Ival atB, axB; compute_section_alpha(B, z_full, atB, axB);
        VecI diff0; for (int i = 0; i < N_DIM; ++i) diff0[i] = Ival(B.u[i]) - Ival(A.u[i]);
        VecI zB = A.Uinv.apply(diff0);
        VecI z_et = A.Uinv.apply(B.et_sec_iv), z_ex = A.Uinv.apply(B.ex_sec_iv);
        for (int i = 0; i < N_DIM; ++i) zB[i] += z_et[i] * atB + z_ex[i] * axB;
        for (int j = 2; j < N_DIM; ++j) {
            VecI colB; for (int i = 0; i < N_DIM; ++i) colB[i] = Ival(B.U[i][j]);
            VecI zc = A.Uinv.apply(colB);
            for (int i = 0; i < N_DIM; ++i) zB[i] += zc[i] * Ival(-1.0, 1.0);
        }
        bool ok = (zB[2].hi < -1.0 || zB[2].lo > 1.0);
        printf("  Branch disjointness (%s vs %s): z_u(%s) in [%+.4f, %+.4f] vs [-1, +1] -> [%s]\n",
               n1.c_str(), n2.c_str(), n2.c_str(), zB[2].lo, zB[2].hi, ok ? "PASS" : "FAIL");
        if (!ok) check1_ok = false;
    };
    check_branch_disj("A0_A0_h1", "K0H_1");
    check_branch_disj("A1_A1_h1", "K1H_1");
    printf("  [%s] %d main pairs O(2)-disjoint (min d >= %.6f); self-refl d >= %.6f, far-rot d >= %.6f, near |<dx,ex>| >= %.6f\n\n",
           check1_ok ? "PASS" : "FAIL", n_main*(n_main-1)/2, min_pair_d, min_refl_d, min_far_d, min_dx_ex);

    // -------------------------------------------------------------------------
    // CHECK 2 & CHECK 3: All 38 Hop-Maps (40 Covering Relations) + First-Return
    // -------------------------------------------------------------------------
    printf("--- CHECK 2 & CHECK 3: %zu Hop-Maps & First-Return ---\n", n_edges);
    struct WorkItem { size_t edge_id; int mode; SubBox sb; };
    std::vector<WorkItem> work;
    for (size_t e = 0; e < n_edges; ++e) {
        const Node& src = nodes[edges[e].src];
        int n_u  = (edges[e].targets.size() > 1) ? 4 : 2;
        int n_s0 = std::max(2, (int)std::ceil(src.col_norm_s0 / 1.4e-4));
        int n_s1 = (src.col_norm_s1 > 6.5e-5) ? 2 : 1;
        for (int iu = 0; iu < n_u; ++iu) {
            double ul = -1.0 + 2.0 * iu / n_u;
            double ur = -1.0 + 2.0 * (iu + 1) / n_u;
            for (int is0 = 0; is0 < n_s0; ++is0) {
                double s0l = -1.0 + 2.0 * is0 / n_s0;
                double s0r = -1.0 + 2.0 * (is0 + 1) / n_s0;
                for (int is1 = 0; is1 < n_s1; ++is1) {
                    double s1l = -1.0 + 2.0 * is1 / n_s1;
                    double s1r = -1.0 + 2.0 * (is1 + 1) / n_s1;
                    work.push_back({e, 0, {ul, ur, s0l, s0r, s1l, s1r}});
                }
            }
        }
        for (int is0 = 0; is0 < n_s0; ++is0) {
            double s0l = -1.0 + 2.0 * is0 / n_s0;
            double s0r = -1.0 + 2.0 * (is0 + 1) / n_s0;
            for (int is1 = 0; is1 < n_s1; ++is1) {
                double s1l = -1.0 + 2.0 * is1 / n_s1;
                double s1r = -1.0 + 2.0 * (is1 + 1) / n_s1;
                work.push_back({e, 1, {-1.0, -1.0, s0l, s0r, s1l, s1r}});
                work.push_back({e, 2, {+1.0, +1.0, s0l, s0r, s1l, s1r}});
            }
        }
    }
    printf("Dispatching %zu initial sub-box tasks across %d threads...\n", work.size(), omp_get_max_threads());
    std::vector<TaskResult> task_res(work.size());

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < work.size(); ++idx) {
        init_rounding_upward();
        const auto& w = work[idx];
        task_res[idx] = run_adaptive_task(ks, nodes, n_main, edges[w.edge_id], w.sb, w.mode, 0);
    }

    struct EdgeAgg {
        bool pass = true;
        bool fr_ok = true;
        double max_s = 0.0;
        double max_tail = 0.0;
        Ival T_hull = Ival(1e9, -1e9);
        Ival th_hull = Ival(1e9, -1e9);
        std::vector<Ival> uL, uR;
        bool init_T = false, init_L = false, init_R = false;
        int n_evals = 0;
        std::string fail_msg;
    };
    std::vector<EdgeAgg> agg(n_edges);
    for (size_t e = 0; e < n_edges; ++e) {
        agg[e].uL.assign(edges[e].targets.size(), Ival(0.0));
        agg[e].uR.assign(edges[e].targets.size(), Ival(0.0));
    }
    int total_evals = 0;
    for (size_t idx = 0; idx < work.size(); ++idx) {
        const auto& w = work[idx];
        const auto& tr = task_res[idx];
        auto& ag = agg[w.edge_id];
        ag.n_evals += tr.n_evals;
        total_evals += tr.n_evals;
        if (!tr.pass) { ag.pass = false; if (ag.fail_msg.empty()) ag.fail_msg = tr.fail_msg; }
        if (!tr.fr_ok) ag.fr_ok = false;
        ag.max_s = std::max(ag.max_s, tr.max_s);
        ag.max_tail = std::max(ag.max_tail, tr.max_tail);
        if (w.mode == 0 && tr.pass) {
            if (!ag.init_T) { ag.T_hull = tr.T_hull; ag.th_hull = tr.th_hull; ag.init_T = true; }
            else { ag.T_hull = hull(ag.T_hull, tr.T_hull); ag.th_hull = hull(ag.th_hull, tr.th_hull); }
        } else if (w.mode == 1 && tr.pass) {
            for (size_t ti = 0; ti < edges[w.edge_id].targets.size(); ++ti)
                ag.uL[ti] = ag.init_L ? hull(ag.uL[ti], tr.u_hull[ti]) : tr.u_hull[ti];
            ag.init_L = true;
        } else if (w.mode == 2 && tr.pass) {
            for (size_t ti = 0; ti < edges[w.edge_id].targets.size(); ++ti)
                ag.uR[ti] = ag.init_R ? hull(ag.uR[ti], tr.u_hull[ti]) : tr.u_hull[ti];
            ag.init_R = true;
        }
    }

    int n_pass_edges = 0, n_pass_cov = 0, total_cov = 0;
    bool all_fr_ok = true;
    for (size_t e = 0; e < n_edges; ++e) {
        auto& ag = agg[e];
        const auto& ed = edges[e];
        total_cov += (int)ed.targets.size();
        for (size_t ti = 0; ti < ed.targets.size(); ++ti) {
            bool sep = ag.init_L && ag.init_R &&
                       ((ag.uL[ti].hi < -1.0 && ag.uR[ti].lo > 1.0) ||
                        (ag.uL[ti].lo > 1.0 && ag.uR[ti].hi < -1.0));
            if (!sep) { ag.pass = false; if (ag.fail_msg.empty()) ag.fail_msg = "exit_not_opposite"; }
        }
        if (ag.pass) { n_pass_edges++; n_pass_cov += (int)ed.targets.size(); }
        if (!ag.fr_ok) all_fr_ok = false;
        std::string tgt_str = nodes[ed.targets[0]].name;
        if (ed.targets.size() > 1) tgt_str += "+" + nodes[ed.targets[1]].name;
        printf("  [%s] %2zu: %-10s -> %-18s | ev=%2d max_s=%.4f tail=%.2e fr=%s | uL=[%+.2f,%+.2f] uR=[%+.2f,%+.2f] | T=[%.5f,%.5f] %s\n",
               ag.pass ? "PASS" : "FAIL", e,
               nodes[ed.src].name.c_str(), tgt_str.c_str(), ag.n_evals,
               ag.max_s, ag.max_tail, ag.fr_ok ? "OK" : "NO",
               ag.uL[0].lo, ag.uL[0].hi, ag.uR[0].lo, ag.uR[0].hi,
               ag.T_hull.lo, ag.T_hull.hi, ag.fail_msg.c_str());
        if (ed.targets.size() > 1) {
            printf("       (branch target %-10s)             |                                    | uL=[%+.2f,%+.2f] uR=[%+.2f,%+.2f]\n",
                   nodes[ed.targets[1]].name.c_str(),
                   ag.uL[1].lo, ag.uL[1].hi, ag.uR[1].lo, ag.uR[1].hi);
        }
    }
    printf("  Check 2 summary: %d / %zu hop-maps (%d / %d covering relations) PASSED (%d total rigorous slice integrations).\n",
           n_pass_edges, n_edges, n_pass_cov, total_cov, total_evals);
    printf("  Check 3 summary: First-return verification on all chains -> [%s]\n\n", all_fr_ok ? "PASS" : "FAIL");

    // -------------------------------------------------------------------------
    // CHECK 4: Milestone 1 (RPO20 & PPO17) + Milestone 3 (Explicit Entropy Bound)
    // -------------------------------------------------------------------------
    printf("--- CHECK 4: Milestone 1 (RPO/PPO Non-TW) & Milestone 3 (Entropy Lower Bound) ---\n");
    bool check4_ok = true;
    auto check_non_tw = [&](int node_id, const char* label) {
        const Node& nd = nodes[node_id];
        VecI nl, F; ks.nonlin(nd.full_box, nl);
        std::array<double, M_MODES+1> tb; ks.bound_tau(nd.full_box, nd.R_tail, tb);
        for (int k = 1; k <= M_MODES; ++k) for (int c = 0; c < 2; ++c) {
            int idx = 2*(k-1) + c;
            F[idx] = ks.lam[k] * nd.full_box[idx] + nl[idx] + Ival(-tb[k], tb[k]);
        }
        VecI dx = ks_dx_iv(ks, nd.full_box);
        // Compute ||pi_8 F||^2 - (<pi_8 F, pi_8 dx>)^2 / ||pi_8 dx||^2
        Ival f2(0.0), d2(0.0), fd(0.0);
        for (int i = 0; i < 16; ++i) { f2 += sqr(F[i]); d2 += sqr(dx[i]); fd += F[i] * dx[i]; }
        Ival res2 = Ival(44.0) * (f2 - sqr(fd) / d2);
        bool ok = (f2.lo > 0.0 && d2.lo > 0.0 && res2.lo > 0.0);
        printf("  [%s] %s (%s): min_{c in R} ||F(u) - c u_x||_{L^2} >= %.6f > 0 (neither eq nor TW)\n",
               ok ? "PASS" : "FAIL", label, nd.name.c_str(), sqrt_dn(std::max(0.0, res2.lo)));
        if (!ok) check4_ok = false;
    };
    check_non_tw(name_to_id.at("A1"), "RPO20");
    check_non_tw(name_to_id.at("A0"), "PPO17");

    // Trace all 10 return chains between the 8 main nodes to sum exact return times and shifts
    auto find_edge = [&](int src_id, int tgt_id) -> int {
        for (size_t e = 0; e < n_edges; ++e)
            if (edges[e].src == src_id)
                for (int t : edges[e].targets) if (t == tgt_id) return (int)e;
        return -1;
    };
    struct ChainDef { const char* label; std::vector<std::string> path; };
    std::vector<ChainDef> chains = {
        {"A0 -> A0  (PPO17)", {"A0",   "A0_A0_h1",   "A0_A0_h2",   "A0_A0_h3",   "A0"}},
        {"A0 -> H01",         {"A0",   "K0H_1",      "K0H_H01_h1", "K0H_H01_h2", "H01"}},
        {"H01 -> M01",        {"H01",  "H01_M01_h1", "H01_M01_h2", "H01_M01_h3", "M01"}},
        {"M01 -> M01b",       {"M01",  "M01_Mb_h1",  "M01_Mb_h2",  "M01_Mb_h3",  "M01b"}},
        {"M01b -> A1",        {"M01b", "M01b_A1_h1", "M01b_A1_h2", "M01b_A1_h3", "A1"}},
        {"A1 -> A1  (RPO20)", {"A1",   "A1_A1_h1",   "A1_A1_h2",   "A1_A1_h3",   "A1"}},
        {"A1 -> H10",         {"A1",   "K1H_1",      "K1H_H10_h1", "K1H_H10_h2", "H10"}},
        {"H10 -> M10",        {"H10",  "H10_M10_h1", "H10_M10_h2", "H10_M10_h3", "M10"}},
        {"M10 -> M10b",       {"M10",  "M10_Mb_h1",  "M10_Mb_h2",  "M10_Mb_h3",  "M10b"}},
        {"M10b -> A0",        {"M10b", "Mb_A0_h1",   "Mb_A0_h2",   "Mb_A0_h3",   "A0"}}
    };
    double T_min_dn = 1e30, T_max_up = 0.0;
    Ival T_rpo20(0.0), ell_rpo20(0.0), T_ppo17(0.0);
    for (const auto& ch : chains) {
        Ival T_sum(0.0), th_sum(0.0);
        for (size_t i = 0; i + 1 < ch.path.size(); ++i) {
            int e = find_edge(name_to_id.at(ch.path[i]), name_to_id.at(ch.path[i+1]));
            if (e < 0 || !agg[e].pass) { check4_ok = false; break; }
            T_sum  += agg[e].T_hull;
            th_sum += agg[e].th_hull;
        }
        printf("  Chain %-18s: T in [%.6f, %.6f], sum_th in [%+.6f, %+.6f]\n",
               ch.label, T_sum.lo, T_sum.hi, th_sum.lo, th_sum.hi);
        T_min_dn = std::min(T_min_dn, T_sum.lo);
        T_max_up = std::max(T_max_up, T_sum.hi);
        if (std::string(ch.label).find("RPO20") != std::string::npos) { T_rpo20 = T_sum; ell_rpo20 = th_sum; }
        if (std::string(ch.label).find("PPO17") != std::string::npos) { T_ppo17 = T_sum; }
    }
    bool rpo_shift_ok = (ell_rpo20.lo > 0.0 && ell_rpo20.hi < 22.0);
    if (!rpo_shift_ok) check4_ok = false;
    // Rigorous Perron root lower bound: p(rho) = rho^6 * (rho - 1)^2 - 1 is strictly increasing on (1, inf)
    Ival rho_lb(1.3797);
    Ival r2 = rho_lb * rho_lb, r6 = r2 * r2 * r2;
    Ival rm1 = rho_lb - Ival(1.0);
    Ival p_val = r6 * rm1 * rm1 - Ival(1.0);
    double ln_rho_lb = 0.32186;
    Ival exp_chk = exp_pt(ln_rho_lb);
    bool rho_ok = (p_val.hi < 0.0) && (exp_chk.hi < rho_lb.lo);
    double h_top_lb = div_dn(ln_rho_lb, T_max_up);
    bool ent_ok = rho_ok && (h_top_lb >= 0.01969);
    if (!ent_ok) check4_ok = false;

    // Conservative outward-rounded decimal printing (FE_DOWNWARD for lower bounds, FE_UPWARD for upper bounds!)
    auto fmt_dn = [](double x, int prec = 8) {
        std::fesetround(FE_DOWNWARD);
        char buf[64]; std::snprintf(buf, sizeof(buf), "%.*f", prec, x);
        init_rounding_upward();
        return std::string(buf);
    };
    auto fmt_up = [](double x, int prec = 8) {
        init_rounding_upward();
        char buf[64]; std::snprintf(buf, sizeof(buf), "%.*f", prec, x);
        return std::string(buf);
    };
    printf("  Milestone 1 RPO20: T in [%s, %s], ell in [%s, %s] (0 < ell < 22: %s)\n",
           fmt_dn(T_rpo20.lo).c_str(), fmt_up(T_rpo20.hi).c_str(),
           fmt_dn(ell_rpo20.lo).c_str(), fmt_up(ell_rpo20.hi).c_str(), rpo_shift_ok ? "PASS" : "FAIL");
    Ival T_ppo_full = Ival(2.0) * T_ppo17;
    printf("  Milestone 1 PPO17: T_pre in [%s, %s], true period 2*T_pre in [%s, %s], ell = 0\n",
           fmt_dn(T_ppo17.lo).c_str(), fmt_up(T_ppo17.hi).c_str(),
           fmt_dn(T_ppo_full.lo).c_str(), fmt_up(T_ppo_full.hi).c_str());
    printf("  Perron root check: p(1.3797) <= %.6e < 0 => rho(A_8) > 1.3797, exp(0.32186) <= %s < 1.3797 [%s]\n",
           p_val.hi, fmt_up(exp_chk.hi, 6).c_str(), rho_ok ? "PASS" : "FAIL");
    printf("  Uniform return time bounds: 0 < %s <= tau(x) <= %s\n",
           fmt_dn(T_min_dn, 6).c_str(), fmt_up(T_max_up, 6).c_str());
    printf("  Milestone 3 Explicit Entropy Lower Bound: h_top(phi_1|_K) >= %s >= 0.01969 > 0 [%s]\n\n",
           fmt_dn(h_top_lb, 6).c_str(), ent_ok ? "PASS" : "FAIL");

    bool all_ok = check1_ok && (n_pass_edges == (int)n_edges) && all_fr_ok && check4_ok;
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global).count();
    printf("===========================================================================\n");
    printf("  FINAL VERDICT: %s (runtime %.2f s on %d threads)\n",
           all_ok ? "ALL CHECKS PASSED -- RIGOROUS CAP COMPLETE!" : "FAILED", secs, omp_get_max_threads());
    printf("===========================================================================\n");
    return all_ok ? 0 : 1;
}
