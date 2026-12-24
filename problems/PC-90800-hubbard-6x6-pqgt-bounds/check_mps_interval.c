/* Independent hardware directed-rounding C99 spectral-norm interval verifier for left-canonical
 * U(1)_up x U(1)_dn MPS wavefunctions.
 *
 * ZERO BLAS, ZERO fast-math, explicit triple loops, IEEE-754 FE_UPWARD / FE_DOWNWARD rounding.
 * Combines:
 *   1. Exact integer left-isometry certificate c_s^2 >= max_{qR} ||V^{[s]}_{qR}||_2^2 via Gershgorin
 *      on (W^T W - 2^{2b} I) in exact __int128 arithmetic (zero rounding error!).
 *   2. Direct contraction of every individual Hubbard term (324 for t'=0, 612 for t'=-1/5) reusing
 *      the precomputed left norm prefix. At each site s, evaluates single-site [lo, hi] from the
 *      exact midpoint E_hat, sets mid_new = 0.5*(lo+hi), bounds local error ||R||_2 <= ||R||_F in
 *      FE_UPWARD, and propagates e_{s+1} = up(c_s^2 * e_s + max_{qR} eps_loc_qR).
 *
 * Compile: gcc -O2 -frounding-math -fno-fast-math -fopenmp check_mps_interval.c -lm -o check_mps_interval
 * Usage:   ./check_mps_interval <mps_file.umps>
 */
#pragma STDC FENV_ACCESS ON

#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static inline double fp_barrier(double x) {
    __asm__ __volatile__("" : "+x"(x));
    return x;
}

static void die(const char *msg) {
    fprintf(stderr, "REJECTED: %s\n", msg);
    exit(1);
}

static void self_test_rounding(void) {
    volatile double one = 1.0, three = 3.0;
    fesetround(FE_DOWNWARD);
    double lo = fp_barrier(one / three);
    fesetround(FE_UPWARD);
    double hi = fp_barrier(one / three);
    fesetround(FE_TONEAREST);
    if (!(lo < hi && (hi - lo) > 0.0 && (hi - lo) < 1e-15))
        die("hardware directed rounding self-test failed");
}

typedef struct { int16_t u, d; } QN;
static const QN Q_LOC[4] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};

typedef struct {
    QN qL, qR;
    int phys, dL, dR;
    int32_t *qi;
    double *mid;  /* exact dyadic = qi * 2^-scale_bits */
} Block;

typedef struct {
    int nb;
    Block *b;
} Site;

typedef struct {
    int lx, ly, nup, ndn, tp_num, tp_den, u_int, scale_bits, L;
    int *perm;
    Site *sites;
} MPS;

static int gcd_int(int a, int b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int t = a % b; a = b; b = t; }
    return a ? a : 1;
}

static MPS load_umps(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) die("cannot open umps file");
    char magic[4];
    if (fread(magic, 1, 4, fp) != 4 || memcmp(magic, "UMPS", 4) != 0) die("bad UMPS magic");
    int32_t hdr[9];
    if (fread(hdr, sizeof(int32_t), 9, fp) != 9) die("bad UMPS header");
    MPS m;
    m.lx = hdr[0]; m.ly = hdr[1]; m.nup = hdr[2]; m.ndn = hdr[3];
    m.tp_num = hdr[4]; m.tp_den = hdr[5]; m.u_int = hdr[6];
    m.scale_bits = hdr[7]; m.L = hdr[8];
    if (m.lx < 1 || m.ly < 1 || m.L != m.lx * m.ly) die("bad lattice dims");
    if (m.tp_den <= 0 || m.scale_bits < 0 || m.scale_bits > 40) die("bad params");
    m.perm = (int*)malloc((size_t)m.L * sizeof(int));
    int32_t *p32 = (int32_t*)malloc((size_t)m.L * sizeof(int32_t));
    if (fread(p32, sizeof(int32_t), m.L, fp) != (size_t)m.L) die("bad perm");
    int *seen = (int*)calloc((size_t)m.L, sizeof(int));
    for (int i = 0; i < m.L; ++i) {
        if (p32[i] < 0 || p32[i] >= m.L || seen[p32[i]]) die("perm not a bijection");
        seen[p32[i]] = 1; m.perm[i] = p32[i];
    }
    free(p32); free(seen);

    m.sites = (Site*)calloc((size_t)m.L, sizeof(Site));
    for (int s = 0; s < m.L; ++s) {
        int32_t nb;
        if (fread(&nb, sizeof(int32_t), 1, fp) != 1 || nb < 1) die("bad nblocks");
        m.sites[s].nb = nb;
        m.sites[s].b = (Block*)calloc((size_t)nb, sizeof(Block));
        for (int bi = 0; bi < nb; ++bi) {
            int32_t bh[7];
            if (fread(bh, sizeof(int32_t), 7, fp) != 7) die("bad block hdr");
            Block *bl = &m.sites[s].b[bi];
            bl->qL.u = (int16_t)bh[0]; bl->qL.d = (int16_t)bh[1];
            bl->phys = bh[2];
            bl->qR.u = (int16_t)bh[3]; bl->qR.d = (int16_t)bh[4];
            bl->dL = bh[5]; bl->dR = bh[6];
            if (bl->phys < 0 || bl->phys >= 4 || bl->dL < 1 || bl->dR < 1) die("bad block dims");
            if (bl->qR.u != bl->qL.u + Q_LOC[bl->phys].u ||
                bl->qR.d != bl->qL.d + Q_LOC[bl->phys].d) die("quantum number mismatch");
            size_t cnt = (size_t)bl->dL * bl->dR;
            bl->qi = (int32_t*)malloc(cnt * sizeof(int32_t));
            bl->mid = (double*)malloc(cnt * sizeof(double));
            if (fread(bl->qi, sizeof(int32_t), cnt, fp) != cnt) die("truncated block data");
            for (size_t i = 0; i < cnt; ++i)
                bl->mid[i] = ldexp((double)bl->qi[i], -m.scale_bits);
        }
    }
    if (fgetc(fp) != EOF) die("trailing bytes");
    fclose(fp);

    for (int bi = 0; bi < m.sites[0].nb; ++bi) {
        Block *bl = &m.sites[0].b[bi];
        if (bl->qL.u != 0 || bl->qL.d != 0 || bl->dL != 1) die("bad left boundary");
    }
    for (int bi = 0; bi < m.sites[m.L - 1].nb; ++bi) {
        Block *bl = &m.sites[m.L - 1].b[bi];
        if (bl->qR.u != m.nup || bl->qR.d != m.ndn || bl->dR != 1) die("bad right boundary");
    }
    for (int s = 0; s < m.L - 1; ++s) {
        for (int bi = 0; bi < m.sites[s].nb; ++bi) {
            Block *bl = &m.sites[s].b[bi];
            for (int bj = 0; bj < m.sites[s + 1].nb; ++bj) {
                Block *br = &m.sites[s + 1].b[bj];
                if (bl->qR.u == br->qL.u && bl->qR.d == br->qL.d && bl->dR != br->dL)
                    die("bond dim mismatch");
            }
        }
    }
    return m;
}

/* Exact __int128 certification of c_s^2 >= max_{qR} ||V^{[s]}_{qR}||_2^2 via Gershgorin */
static double *certify_c2(const MPS *mps, double *max_c2_out) {
    int L = mps->L;
    double *c2 = (double*)calloc((size_t)L, sizeof(double));
    __int128 two_2b = ((__int128)1) << (2 * mps->scale_bits);
    double inv_two_2b = ldexp(1.0, -2 * mps->scale_bits);
    double max_c2 = 1.0;

    #pragma omp parallel for schedule(dynamic) reduction(max:max_c2)
    for (int s = 0; s < L - 1; ++s) {
        const Site *st = &mps->sites[s];
        /* Collect unique qR */
        QN qrs[1024];
        int nq = 0;
        for (int bi = 0; bi < st->nb; ++bi) {
            QN q = st->b[bi].qR;
            int found = 0;
            for (int k = 0; k < nq; ++k) if (qrs[k].u == q.u && qrs[k].d == q.d) { found = 1; break; }
            if (!found) {
                if (nq >= 1024) die("too many QNs");
                qrs[nq++] = q;
            }
        }
        unsigned __int128 worst_inf = 0;
        for (int qi = 0; qi < nq; ++qi) {
            QN q = qrs[qi];
            int cols = 0;
            for (int bi = 0; bi < st->nb; ++bi)
                if (st->b[bi].qR.u == q.u && st->b[bi].qR.d == q.d) { cols = st->b[bi].dR; break; }
            __int128 *G = (__int128*)calloc((size_t)cols * cols, sizeof(__int128));
            for (int bi = 0; bi < st->nb; ++bi) {
                const Block *bl = &st->b[bi];
                if (bl->qR.u != q.u || bl->qR.d != q.d) continue;
                int r = bl->dL, c = bl->dR;
                for (int p = 0; p < r; ++p) {
                    const int32_t *wp = bl->qi + (size_t)p * c;
                    for (int i = 0; i < c; ++i) {
                        __int128 wi = (__int128)wp[i];
                        if (wi == 0) continue;
                        __int128 *gi = G + (size_t)i * c;
                        for (int j = i; j < c; ++j) {
                            gi[j] += wi * (__int128)wp[j];
                        }
                    }
                }
            }
            for (int i = 0; i < cols; ++i) {
                for (int j = 0; j < i; ++j) G[(size_t)i * cols + j] = G[(size_t)j * cols + i];
                G[(size_t)i * cols + i] -= two_2b;
            }
            for (int i = 0; i < cols; ++i) {
                unsigned __int128 rs = 0;
                for (int j = 0; j < cols; ++j) {
                    __int128 v = G[(size_t)i * cols + j];
                    rs += (v < 0) ? (unsigned __int128)(-v) : (unsigned __int128)v;
                }
                if (rs > worst_inf) worst_inf = rs;
            }
            free(G);
        }
        fesetround(FE_UPWARD);
        double ratio = fp_barrier((double)worst_inf * inv_two_2b);
        double val = fp_barrier(1.0 + ratio);
        fesetround(FE_TONEAREST);
        c2[s] = val;
        if (val > max_c2) max_c2 = val;
    }

    /* Final site L - 1: dR == 1 */
    unsigned __int128 ss = 0;
    const Site *last = &mps->sites[L - 1];
    for (int bi = 0; bi < last->nb; ++bi) {
        const Block *bl = &last->b[bi];
        if (bl->dR != 1) die("last site dR != 1");
        size_t cnt = (size_t)bl->dL;
        for (size_t i = 0; i < cnt; ++i) {
            __int128 v = (__int128)bl->qi[i];
            ss += (unsigned __int128)(v * v);
        }
    }
    fesetround(FE_UPWARD);
    c2[L - 1] = fp_barrier((double)ss * inv_two_2b);
    fesetround(FE_TONEAREST);
    *max_c2_out = max_c2;
    return c2;
}

typedef struct { int r, c; double *mid; } DMat;
static DMat dmat_alloc(int r, int c) {
    DMat m; m.r = r; m.c = c;
    m.mid = (double*)calloc((size_t)r * c, sizeof(double));
    return m;
}
static void dmat_free(DMat *m) { free(m->mid); m->mid = NULL; }

typedef struct { int r, c; double *lo, *hi; } IMat;
static IMat imat_alloc(int r, int c) {
    IMat m; m.r = r; m.c = c;
    m.lo = (double*)calloc((size_t)r * c, sizeof(double));
    m.hi = (double*)calloc((size_t)r * c, sizeof(double));
    return m;
}
static void imat_free(IMat *m) { free(m->lo); free(m->hi); m->lo = m->hi = NULL; }

typedef struct {
    int qBu, qBd, qKu, qKd, used;
    DMat m;
} EnvEntry;

typedef struct {
    int cap, len;
    EnvEntry *e;
} EnvTable;

static uint64_t hash_q(int qBu, int qBd, int qKu, int qKd) {
    uint64_t h = (uint64_t)(uint16_t)qBu;
    h = (h << 12) ^ (uint64_t)(uint16_t)qBd;
    h = (h << 12) ^ (uint64_t)(uint16_t)qKu;
    h = (h << 12) ^ (uint64_t)(uint16_t)qKd;
    h ^= h >> 33; h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ULL;
    return h ^ (h >> 33);
}

static EnvTable env_new(int cap) {
    EnvTable t; t.cap = cap; t.len = 0;
    t.e = (EnvEntry*)calloc((size_t)cap, sizeof(EnvEntry));
    return t;
}
static void env_free(EnvTable *t) {
    for (int i = 0; i < t->cap; ++i) if (t->e[i].used) dmat_free(&t->e[i].m);
    free(t->e); t->e = NULL; t->cap = t->len = 0;
}
static void env_grow(EnvTable *t) {
    EnvTable n = env_new(t->cap * 2);
    for (int i = 0; i < t->cap; ++i) {
        if (!t->e[i].used) continue;
        uint64_t idx = hash_q(t->e[i].qBu, t->e[i].qBd, t->e[i].qKu, t->e[i].qKd) & (n.cap - 1);
        while (n.e[idx].used) idx = (idx + 1) & (n.cap - 1);
        n.e[idx] = t->e[i];
        n.len++;
    }
    free(t->e); *t = n;
}
static DMat *env_get_or_create(EnvTable *t, int qBu, int qBd, int qKu, int qKd, int r, int c) {
    if (t->len * 2 >= t->cap) env_grow(t);
    uint64_t idx = hash_q(qBu, qBd, qKu, qKd) & (t->cap - 1);
    while (t->e[idx].used) {
        if (t->e[idx].qBu == qBu && t->e[idx].qBd == qBd &&
            t->e[idx].qKu == qKu && t->e[idx].qKd == qKd) return &t->e[idx].m;
        idx = (idx + 1) & (t->cap - 1);
    }
    t->e[idx] = (EnvEntry){qBu, qBd, qKu, qKd, 1, dmat_alloc(r, c)};
    t->len++;
    return &t->e[idx].m;
}

typedef struct {
    int qBu, qBd, qKu, qKd, used;
    IMat m;
} IEnvEntry;
typedef struct { int cap, len; IEnvEntry *e; } IEnvTable;

static IEnvTable ienv_new(int cap) {
    IEnvTable t; t.cap = cap; t.len = 0;
    t.e = (IEnvEntry*)calloc((size_t)cap, sizeof(IEnvEntry));
    return t;
}
static void ienv_free(IEnvTable *t) {
    for (int i = 0; i < t->cap; ++i) if (t->e[i].used) imat_free(&t->e[i].m);
    free(t->e); t->e = NULL; t->cap = t->len = 0;
}
static void ienv_grow(IEnvTable *t) {
    IEnvTable n = ienv_new(t->cap * 2);
    for (int i = 0; i < t->cap; ++i) {
        if (!t->e[i].used) continue;
        uint64_t idx = hash_q(t->e[i].qBu, t->e[i].qBd, t->e[i].qKu, t->e[i].qKd) & (n.cap - 1);
        while (n.e[idx].used) idx = (idx + 1) & (n.cap - 1);
        n.e[idx] = t->e[i];
        n.len++;
    }
    free(t->e); *t = n;
}
static IMat *ienv_get_or_create(IEnvTable *t, int qBu, int qBd, int qKu, int qKd, int r, int c) {
    if (t->len * 2 >= t->cap) ienv_grow(t);
    uint64_t idx = hash_q(qBu, qBd, qKu, qKd) & (t->cap - 1);
    while (t->e[idx].used) {
        if (t->e[idx].qBu == qBu && t->e[idx].qBd == qBd &&
            t->e[idx].qKu == qKu && t->e[idx].qKd == qKd) return &t->e[idx].m;
        idx = (idx + 1) & (t->cap - 1);
    }
    t->e[idx] = (IEnvEntry){qBu, qBd, qKu, qKd, 1, imat_alloc(r, c)};
    t->len++;
    return &t->e[idx].m;
}

/* Single-site exact midpoint -> interval product in FE_UPWARD!
 * Compute EA = E_mid * A_exact (IMat), then dst += ov * Ab_exact^T * EA (IMat).
 */
static void imat_mul_exact_dd_upmode(IMat *EA, const double *E, const double *A, int r, int k, int c) {
    for (int i = 0; i < r; ++i) {
        const double *ei = E + (size_t)i * k;
        double *lo = EA->lo + (size_t)i * c;
        double *hi = EA->hi + (size_t)i * c;
        for (int p = 0; p < k; ++p) {
            double ev = ei[p];
            if (ev == 0.0) continue;
            const double *ap = A + (size_t)p * c;
            for (int j = 0; j < c; ++j) {
                double av = ap[j];
                if (av == 0.0) continue;
                /* In FE_UPWARD: down(ev*av) = -up((-ev)*av) */
                double neg_lo = fp_barrier((-ev) * av);
                double pos_hi = fp_barrier(ev * av);
                lo[j] = -fp_barrier((-lo[j]) + neg_lo);
                hi[j] = fp_barrier(hi[j] + pos_hi);
            }
        }
    }
}

static void imat_mac_leftT_upmode(IMat *C, const double *A, const IMat *B, int ov) {
    int r = C->r, k = B->r, c = C->c;
    for (int p = 0; p < k; ++p) {
        const double *ap = A + (size_t)p * r;
        const double *blo = B->lo + (size_t)p * c;
        const double *bhi = B->hi + (size_t)p * c;
        for (int i = 0; i < r; ++i) {
            double av = (ov > 0) ? ap[i] : -ap[i];
            if (av == 0.0) continue;
            double *clo = C->lo + (size_t)i * c;
            double *chi = C->hi + (size_t)i * c;
            if (av > 0.0) {
                for (int j = 0; j < c; ++j) {
                    double neg_lo = fp_barrier(av * (-blo[j]));
                    double pos_hi = fp_barrier(av * bhi[j]);
                    clo[j] = -fp_barrier((-clo[j]) + neg_lo);
                    chi[j] = fp_barrier(chi[j] + pos_hi);
                }
            } else {
                for (int j = 0; j < c; ++j) {
                    double neg_lo = fp_barrier(av * (-bhi[j]));
                    double pos_hi = fp_barrier(av * blo[j]);
                    clo[j] = -fp_barrier((-clo[j]) + neg_lo);
                    chi[j] = fp_barrier(chi[j] + pos_hi);
                }
            }
        }
    }
}

static void step_env_spectral(const EnvTable *env, double err_in, const Site *st,
                              const int op[4][4], double c2_s, EnvTable *out_env, double *err_out) {
    IEnvTable ienv = ienv_new(env->cap > 64 ? env->cap : 64);
    fesetround(FE_UPWARD);

    for (int ei = 0; ei < env->cap; ++ei) {
        if (!env->e[ei].used) continue;
        const EnvEntry *ee = &env->e[ei];
        for (int sk = 0; sk < 4; ++sk) {
            int act_sb[4], act_v[4], nact = 0;
            for (int sb = 0; sb < 4; ++sb) {
                int v = op[sb][sk];
                if (v != 0) { act_sb[nact] = sb; act_v[nact] = v; nact++; }
            }
            if (!nact) continue;
            for (int bk = 0; bk < st->nb; ++bk) {
                const Block *Ak = &st->b[bk];
                if (Ak->phys != sk || Ak->qL.u != ee->qKu || Ak->qL.d != ee->qKd) continue;
                IMat EA = imat_alloc(ee->m.r, Ak->dR);
                imat_mul_exact_dd_upmode(&EA, ee->m.mid, Ak->mid, ee->m.r, Ak->dL, Ak->dR);
                for (int ai = 0; ai < nact; ++ai) {
                    int sb = act_sb[ai], ov = act_v[ai];
                    for (int bb = 0; bb < st->nb; ++bb) {
                        const Block *Ab = &st->b[bb];
                        if (Ab->phys != sb || Ab->qL.u != ee->qBu || Ab->qL.d != ee->qBd) continue;
                        IMat *dst = ienv_get_or_create(&ienv, Ab->qR.u, Ab->qR.d, Ak->qR.u, Ak->qR.d, Ab->dR, Ak->dR);
                        imat_mac_leftT_upmode(dst, Ab->mid, &EA, ov);
                    }
                }
                imat_free(&EA);
            }
        }
    }

    /* Collapse each block [lo, hi] -> midpoint mid_new = 0.5*(lo+hi), local spectral err <= ||dev||_F */
    *out_env = env_new(ienv.cap);
    double max_eps = 0.0;
    for (int i = 0; i < ienv.cap; ++i) {
        if (!ienv.e[i].used) continue;
        const IEnvEntry *ie = &ienv.e[i];
        DMat *dst = env_get_or_create(out_env, ie->qBu, ie->qBd, ie->qKu, ie->qKd, ie->m.r, ie->m.c);
        size_t cnt = (size_t)ie->m.r * ie->m.c;
        fesetround(FE_TONEAREST);
        for (size_t t = 0; t < cnt; ++t) {
            dst->mid[t] = fp_barrier(0.5 * (ie->m.lo[t] + ie->m.hi[t]));
        }
        fesetround(FE_UPWARD);
        double ss = 0.0;
        for (size_t t = 0; t < cnt; ++t) {
            double dm = dst->mid[t];
            double d1 = fp_barrier(ie->m.hi[t] + (-dm));
            double d2 = fp_barrier(dm + (-ie->m.lo[t]));
            double dv = (d1 > d2) ? d1 : d2;
            if (dv < 0.0) dv = 0.0;
            ss = fp_barrier(ss + fp_barrier(dv * dv));
        }
        double eps = fp_barrier(sqrt(ss));
        if (eps > max_eps) max_eps = eps;
    }
    fesetround(FE_UPWARD);
    *err_out = fp_barrier(fp_barrier(c2_s * err_in) + max_eps);
    fesetround(FE_TONEAREST);
    ienv_free(&ienv);
}

static EnvTable env_clone(const EnvTable *src) {
    EnvTable d = env_new(src->cap);
    for (int i = 0; i < src->cap; ++i) {
        if (!src->e[i].used) continue;
        DMat *dm = env_get_or_create(&d, src->e[i].qBu, src->e[i].qBd, src->e[i].qKu, src->e[i].qKd, src->e[i].m.r, src->e[i].m.c);
        memcpy(dm->mid, src->e[i].m.mid, (size_t)dm->r * dm->c * sizeof(double));
    }
    return d;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Usage: %s <mps.umps>\n", argv[0]); return 1; }
    self_test_rounding();
    MPS mps = load_umps(argv[1]);
    int L = mps.L;

    double t0 = omp_get_wtime();
    double max_c2 = 1.0;
    double *c2 = certify_c2(&mps, &max_c2);
    if (max_c2 >= 1.1) die("MPS not left-canonical (max c_s^2 >= 1.1)");

    const int I4[4][4]     = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    const int F4[4][4]     = {{1,0,0,0},{0,-1,0,0},{0,0,-1,0},{0,0,0,1}};
    const int NUP[4][4]    = {{0,0,0,0},{0,1,0,0},{0,0,0,0},{0,0,0,1}};
    const int NDN[4][4]    = {{0,0,0,0},{0,0,0,0},{0,0,1,0},{0,0,0,1}};
    const int NUD[4][4]    = {{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,1}};
    const int CUP[4][4]    = {{0,1,0,0},{0,0,0,0},{0,0,0,1},{0,0,0,0}};
    const int CDUP[4][4]   = {{0,0,0,0},{1,0,0,0},{0,0,0,0},{0,0,1,0}};
    const int CDN[4][4]    = {{0,0,1,0},{0,0,0,-1},{0,0,0,0},{0,0,0,0}};
    const int CDDN[4][4]   = {{0,0,0,0},{0,0,0,0},{1,0,0,0},{0,-1,0,0}};
    const int CDUP_F[4][4] = {{0,0,0,0},{1,0,0,0},{0,0,0,0},{0,0,-1,0}};
    const int F_CUP[4][4]  = {{0,1,0,0},{0,0,0,0},{0,0,0,-1},{0,0,0,0}};
    const int CDDN_F[4][4] = {{0,0,0,0},{0,0,0,0},{1,0,0,0},{0,1,0,0}};
    const int F_CDN[4][4]  = {{0,0,1,0},{0,0,0,1},{0,0,0,0},{0,0,0,0}};

    /* Precompute left identity prefix L_envs[0..L] */
    EnvTable *L_envs = (EnvTable*)malloc((size_t)(L + 1) * sizeof(EnvTable));
    double *L_errs = (double*)calloc((size_t)(L + 1), sizeof(double));
    L_envs[0] = env_new(16);
    env_get_or_create(&L_envs[0], 0, 0, 0, 0, 1, 1)->mid[0] = 1.0;
    L_errs[0] = 0.0;
    for (int s = 0; s < L; ++s) {
        step_env_spectral(&L_envs[s], L_errs[s], &mps.sites[s], I4, c2[s], &L_envs[s + 1], &L_errs[s + 1]);
    }
    double n_mid = 0.0;
    for (int i = 0; i < L_envs[L].cap; ++i)
        if (L_envs[L].e[i].used) { n_mid = L_envs[L].e[i].m.mid[0]; break; }
    fesetround(FE_DOWNWARD); double n_lo = fp_barrier(n_mid - L_errs[L]);
    fesetround(FE_UPWARD);   double n_hi = fp_barrier(n_mid + L_errs[L]);
    fesetround(FE_TONEAREST);
    if (!(n_lo > 0.0)) die("norm not proved positive");

    /* Exact integer-scaled hopping */
    int g = gcd_int(mps.tp_num, mps.tp_den);
    int tp_num = mps.tp_num / g, tp_den = mps.tp_den / g;
    int h_scale = tp_den, u_scaled = mps.u_int * h_scale;
    int *h_orig = (int*)calloc((size_t)L * L, sizeof(int));
    const int dxs[8] = {1,-1,0,0,1,1,-1,-1};
    const int dys[8] = {0,0,1,-1,1,-1,1,-1};
    for (int x = 0; x < mps.lx; ++x)
        for (int y = 0; y < mps.ly; ++y) {
            int i = x * mps.ly + y;
            for (int t = 0; t < 8; ++t) {
                int amp = (t < 4) ? h_scale : tp_num;
                if (amp == 0) continue;
                int j = ((x + dxs[t] + mps.lx) % mps.lx) * mps.ly + ((y + dys[t] + mps.ly) % mps.ly);
                h_orig[j * L + i] -= amp;
            }
        }
    int *h_perm = (int*)calloc((size_t)L * L, sizeof(int));
    for (int p = 0; p < L; ++p)
        for (int q = 0; q < L; ++q)
            h_perm[p * L + q] = h_orig[mps.perm[p] * L + mps.perm[q]];
    free(h_orig);

    typedef struct { int kind, i, j, coeff; } Term;
    Term *terms = (Term*)malloc((size_t)(L * 3 + 2 * L * L) * sizeof(Term));
    int nt = 0;
    for (int i = 0; i < L; ++i) {
        if (u_scaled != 0) terms[nt++] = (Term){0, i, i, u_scaled};
        if (h_perm[i * L + i] != 0) {
            terms[nt++] = (Term){1, i, i, h_perm[i * L + i]};
            terms[nt++] = (Term){2, i, i, h_perm[i * L + i]};
        }
        for (int j = i + 1; j < L; ++j) {
            int amp = h_perm[i * L + j];
            if (amp != 0) {
                terms[nt++] = (Term){3, i, j, amp};
                terms[nt++] = (Term){4, i, j, amp};
                terms[nt++] = (Term){5, i, j, amp};
                terms[nt++] = (Term){6, i, j, amp};
            }
        }
    }

    double *t_lo = (double*)calloc((size_t)nt, sizeof(double));
    double *t_hi = (double*)calloc((size_t)nt, sizeof(double));

    #pragma omp parallel for schedule(dynamic)
    for (int ti = 0; ti < nt; ++ti) {
        Term tm = terms[ti];
        EnvTable env = env_clone(&L_envs[tm.i]);
        double err = L_errs[tm.i];
        for (int s = tm.i; s < L; ++s) {
            const int (*op)[4] = I4;
            if (tm.kind == 0 && s == tm.i) op = NUD;
            else if (tm.kind == 1 && s == tm.i) op = NUP;
            else if (tm.kind == 2 && s == tm.i) op = NDN;
            else if (tm.kind >= 3) {
                if (s == tm.i) op = (tm.kind==3?CDUP_F : tm.kind==4?F_CUP : tm.kind==5?CDDN_F : F_CDN);
                else if (s < tm.j) op = F4;
                else if (s == tm.j) op = (tm.kind==3?CUP : tm.kind==4?CDUP : tm.kind==5?CDN : CDDN);
            }
            EnvTable nxt;
            double nxt_err;
            step_env_spectral(&env, err, &mps.sites[s], op, c2[s], &nxt, &nxt_err);
            env_free(&env);
            env = nxt;
            err = nxt_err;
        }
        double val = 0.0;
        for (int k = 0; k < env.cap; ++k) if (env.e[k].used) { val = env.e[k].m.mid[0]; break; }
        env_free(&env);
        fesetround(FE_UPWARD);
        double lo = -fp_barrier((-val) + err);
        double hi = fp_barrier(val + err);
        double c = (double)tm.coeff;
        if (c > 0.0) { t_lo[ti] = -fp_barrier((-lo) * c); t_hi[ti] = fp_barrier(hi * c); }
        else         { t_lo[ti] = -fp_barrier((-hi) * c); t_hi[ti] = fp_barrier(lo * c); }
        fesetround(FE_TONEAREST);
    }

    fesetround(FE_UPWARD);
    double sum_neg_lo = 0.0, sum_hi = 0.0;
    for (int ti = 0; ti < nt; ++ti) {
        sum_neg_lo = fp_barrier(sum_neg_lo + (-t_lo[ti]));
        sum_hi = fp_barrier(sum_hi + t_hi[ti]);
    }
    double e_lo = -sum_neg_lo, e_hi = sum_hi;
    double denom_hi = fp_barrier((double)L * fp_barrier((double)h_scale * n_hi));
    fesetround(FE_DOWNWARD);
    double denom_lo = fp_barrier((double)L * fp_barrier((double)h_scale * n_lo));

    double b_lo = 1e300, b_hi = -1e300;
    double es[2] = {e_lo, e_hi}, ds[2] = {denom_lo, denom_hi};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            fesetround(FE_DOWNWARD); double vl = fp_barrier(es[i] / ds[j]);
            fesetround(FE_UPWARD);   double vh = fp_barrier(es[i] / ds[j]);
            if (vl < b_lo) b_lo = vl;
            if (vh > b_hi) b_hi = vh;
        }
    fesetround(FE_TONEAREST);
    double dt = omp_get_wtime() - t0;

    printf("{\n");
    printf(" \"checker\": \"check_mps_interval_c_spectral\",\n");
    printf(" \"lattice\": \"%dx%d\",\n", mps.lx, mps.ly);
    printf(" \"nup\": %d, \"ndn\": %d, \"tp\": \"%d/%d\", \"u\": %d,\n", mps.nup, mps.ndn, tp_num, tp_den, mps.u_int);
    printf(" \"max_c2_left_iso\": %.9f,\n", max_c2);
    printf(" \"direct_terms\": %d,\n", nt);
    printf(" \"norm_lo\": %.17g, \"norm_hi\": %.17g,\n", n_lo, n_hi);
    printf(" \"energy_per_site_lo\": %.17g,\n", b_lo);
    printf(" \"energy_per_site_hi\": %.17g,\n", b_hi);
    printf(" \"error_width\": %.3e,\n", b_hi - b_lo);
    printf(" \"elapsed_s\": %.2f\n", dt);
    printf("}\n");

    for (int s = 0; s <= L; ++s) env_free(&L_envs[s]);
    free(L_envs); free(L_errs); free(c2); free(terms); free(t_lo); free(t_hi); free(h_perm); free(mps.perm);
    for (int s = 0; s < L; ++s) {
        for (int bi = 0; bi < mps.sites[s].nb; ++bi) { free(mps.sites[s].b[bi].qi); free(mps.sites[s].b[bi].mid); }
        free(mps.sites[s].b);
    }
    free(mps.sites);
    return 0;
}
