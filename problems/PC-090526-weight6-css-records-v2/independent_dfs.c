/* Standalone C99 exact CSS distance verifier (zero RREF, zero stab pruning).
 * Arg stride checks q0=0,stride,... (valid iff +1 mod stride preserves HX,HZ). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define MAXN 640
#define MAXM 640
#define MAXK 128
static int N, M, K, MAXD, WLIM, STRIDE = 1, clen[MAXM], chk[MAXM][8], qlen[MAXN], qchk[MAXN][6];
static uint64_t lmask[MAXN][2];
typedef struct {
    uint8_t st[MAXN], par[MAXM]; int8_t rem[MAXM]; int deg[MAXN], tch[MAXN];
    int unsat[MAXM], upos[MAXM], nu, trail[MAXN], nt, w, found, wlen, wit[64];
    uint64_t lp[2], nodes;
} St;
static inline void flip_u(St *s, int c) {
    if (s->par[c]) { s->upos[c] = s->nu; s->unsat[s->nu++] = c; }
    else { int p = s->upos[c], l = s->unsat[--s->nu]; s->unsat[p] = l; s->upos[l] = p; s->upos[c] = -1; }
}
static inline int setq(St *s, int q, uint8_t v) {
    if (s->st[q]) return s->st[q] == v;
    if (v == 1 && s->w >= WLIM) return 0;
    s->st[q] = v; s->trail[s->nt++] = q;
    if (v == 1) { s->w++; s->lp[0] ^= lmask[q][0]; s->lp[1] ^= lmask[q][1];
        for (int i = 0; i < qlen[q]; ++i) { int c = qchk[q][i]; s->rem[c]--; s->par[c] ^= 1; flip_u(s, c); }
    } else for (int i = 0; i < qlen[q]; ++i) s->rem[qchk[q][i]]--;
    return 1;
}
static int prop(St *s, int q0, uint8_t v0) {
    int h = s->nt; if (!setq(s, q0, v0)) return 0;
    while (h < s->nt) {
        int q = s->trail[h++];
        for (int i = 0; i < qlen[q]; ++i) {
            int c = qchk[q][i], r = s->rem[c];
            if (!r) { if (s->par[c]) return 0; }
            else if (r == 1) for (int j = 0; j < clen[c]; ++j)
                if (!s->st[chk[c][j]]) { if (!setq(s, chk[c][j], s->par[c] ? 1 : 2)) return 0; break; }
        }
    }
    return 1;
}
static inline void undo(St *s, int mk) {
    while (s->nt > mk) {
        int q = s->trail[--s->nt]; uint8_t v = s->st[q]; s->st[q] = 0;
        if (v == 1) { s->w--; s->lp[0] ^= lmask[q][0]; s->lp[1] ^= lmask[q][1];
            for (int i = 0; i < qlen[q]; ++i) { int c = qchk[q][i]; s->rem[c]++; s->par[c] ^= 1; flip_u(s, c); }
        } else for (int i = 0; i < qlen[q]; ++i) s->rem[qchk[q][i]]++;
    }
}
static int deg_lb(St *s) {
    int n_t = 0, cnt[7] = {0}, lbd = 0, ru = s->nu;
    for (int i = 0; i < s->nu; ++i) { int c = s->unsat[i];
        for (int j = 0; j < clen[c]; ++j) { int q = chk[c][j]; if (!s->st[q]) { if (!s->deg[q]) s->tch[n_t++] = q; s->deg[q]++; } } }
    for (int i = 0; i < n_t; ++i) { int d = s->deg[s->tch[i]]; cnt[d < 6 ? d : 6]++; s->deg[s->tch[i]] = 0; }
    for (int d = MAXD < 6 ? MAXD : 6; d >= 1 && ru > 0; --d) { int t = cnt[d];
        if (t * d >= ru) { lbd += (ru + d - 1) / d; ru = 0; } else { lbd += t; ru -= t * d; } }
    return ru > 0 ? WLIM + 1 : lbd;
}
static void dfs(St *s) {
    if (s->found) return;
    s->nodes++;
    if (!s->nu) { if (s->lp[0] | s->lp[1]) { s->found = 1; s->wlen = 0;
        for (int i = 0; i < s->nt; ++i) if (s->st[s->trail[i]] == 1) s->wit[s->wlen++] = s->trail[i]; } return; }
    if (s->w + deg_lb(s) > WLIM) return;
    int bc = s->unsat[0], br = s->rem[bc], cands[8], nc = 0, mo = s->nt;
    for (int i = 1; i < s->nu; ++i) if (s->rem[s->unsat[i]] < br) { bc = s->unsat[i]; br = s->rem[bc]; if (br <= 2) break; }
    for (int j = 0; j < clen[bc]; ++j) if (!s->st[chk[bc][j]]) cands[nc++] = chk[bc][j];
    for (int i = 0; i < nc && !s->found; ++i) {
        int q = cands[i]; if (s->st[q]) { if (s->st[q] == 1) { dfs(s); break; } continue; }
        int mb = s->nt; if (prop(s, q, 1)) dfs(s); undo(s, mb); if (s->found || !prop(s, q, 2)) break;
    }
    undo(s, mo);
}
int main(int argc, char **argv) {
    if (argc < 3) return 1;
    FILE *f = fopen(argv[1], "r"); if (!f) return 2;
    WLIM = atoi(argv[2]); int thr = argc > 3 ? atoi(argv[3]) : 16; if (argc > 4) STRIDE = atoi(argv[4]);
    if (fscanf(f, "%d %d %d %d", &N, &M, &K, &MAXD) != 4 || N > MAXN || M > MAXM || K > MAXK || STRIDE < 1) return 3;
    for (int c = 0; c < M; ++c) {
        if (fscanf(f, "%d", &clen[c]) != 1 || clen[c] > 8) return 4;
        for (int j = 0; j < clen[c]; ++j) { if (fscanf(f, "%d", &chk[c][j]) != 1) return 4; qchk[chk[c][j]][qlen[chk[c][j]]++] = c; }
    }
    for (int l = 0, len, q; l < K; ++l) {
        if (fscanf(f, "%d", &len) != 1) return 5;
        for (int j = 0; j < len; ++j) { if (fscanf(f, "%d", &q) != 1) return 5; lmask[q][l >> 6] ^= 1ULL << (l & 63); }
    }
    fclose(f);
#ifdef _OPENMP
    omp_set_num_threads(thr);
#endif
    uint64_t total_nodes = 0; int any_found = 0, fw_len = 0, fw[64], nroots = (N + STRIDE - 1) / STRIDE;
#pragma omp parallel for schedule(dynamic, 1) reduction(+:total_nodes)
    for (int ri = 0; ri < nroots; ++ri) {
        int af = 0;
#pragma omp atomic read
        af = any_found;
        if (af) continue;
        int q0 = ri * STRIDE, ok = 1; St *s = calloc(1, sizeof(St));
        for (int c = 0; c < M; ++c) { s->rem[c] = (int8_t)clen[c]; s->upos[c] = -1; }
        for (int q = 0; q < q0; ++q) if (!prop(s, q, 2)) { ok = 0; break; }
        if (ok && prop(s, q0, 1)) dfs(s);
        total_nodes += s->nodes;
        if (s->found) {
#pragma omp critical
            if (!any_found || s->wlen < fw_len) {
#pragma omp atomic write
                any_found = 1;
                fw_len = s->wlen; memcpy(fw, s->wit, fw_len * sizeof(int)); } }
        free(s);
    }
    if (any_found) { printf("FOUND wt=%d nodes=%llu roots=%d wit=", fw_len, (unsigned long long)total_nodes, nroots);
        for (int i = 0; i < fw_len; ++i) printf("%s%d", i ? "," : "", fw[i]);
        putchar('\n'); } else printf("NONE w_lim=%d nodes=%llu roots=%d\n", WLIM, (unsigned long long)total_nodes, nroots);
    return 0; }
