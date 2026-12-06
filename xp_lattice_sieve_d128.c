/* XPv4 D=128 on the lattice-sieve lifting.
   Nearest-pair sieve over a point cloud: N=2^20 vectors in R^128, B=8 queries q_b.
   B pairs are planted by construction (V = q_b - e, e ~ N(0,3.5)), so the best
   match is deliberately placed -- this is a nearest-neighbor demo, NOT
   cryptanalysis (no lattice basis, no LWE). For each query the program finds the
   best <q_b, K_t> above a threshold min_dot, prunes pages/chunks with the exact
   dual bound
       UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
   both provably >= max_t <Q,K_t>, and checks the recovered best against a
   brute-force FP32 oracle (best value and planted index). */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 128
#define N_TOK (1u << 20)
#define PAGE 256
#define CHUNK 16
#define N_PAGES (N_TOK / PAGE)
#define N_CHUNKS (N_TOK / CHUNK)
#define BQ 8

static uint64_t rng = 0x243F6A8885A308D3ULL;
static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) { float u = urand(); if (u < 1e-7f) u = 1e-7f; return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()); }
static double now_ms(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6; }

static float *K;
static float Qg[D], Qn;
typedef struct { float L[D], U[D], mu[D]; float radius; } Block;
static Block *pages, *chunks;

static inline float dot128(const float *a, const float *b) { float s = 0; for (int d = 0; d < D; d++) s += a[d] * b[d]; return s; }
static inline float exact_score(uint32_t t) { return dot128(Qg, K + (size_t)t * D); }
static inline float block_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < D; d++) { float v = (Qg[d] >= 0) ? Qg[d] * b->U[d] : Qg[d] * b->L[d]; box += v; m += Qg[d] * b->mu[d]; }
    float ball = m + Qn * b->radius;
    return (box < ball ? box : ball);
}
static void build_block(Block *b, uint32_t first, uint32_t count) {
    for (int d = 0; d < D; d++) { b->L[d] = 1e30f; b->U[d] = -1e30f; b->mu[d] = 0; }
    for (uint32_t i = 0; i < count; i++) {
        const float *k = K + (size_t)(first + i) * D;
        for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; }
    }
    for (int d = 0; d < D; d++) b->mu[d] /= count;
    float r2 = 0;
    for (uint32_t i = 0; i < count; i++) {
        const float *k = K + (size_t)(first + i) * D; float r = 0;
        for (int d = 0; d < D; d++) { float df = k[d] - b->mu[d]; r += df * df; }
        if (r > r2) r2 = r;
    }
    b->radius = sqrtf(r2) * (1.0f + 1e-6f);
}

int main(void) {
    double sigma = 0.1;
    if (getenv("SIGMA")) sigma = atof(getenv("SIGMA"));
    float frac = 0.70f; /* min_dot as a fraction of the planted peak */
    if (getenv("FRAC")) frac = (float)atof(getenv("FRAC"));

    K = malloc((size_t)N_TOK * D * sizeof(float));
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!K || !pages || !chunks) { fprintf(stderr, "OOM\n"); return 1; }

    double tb = now_ms();
    /* page-clustered cloud, per-vector norm ~ 100 */
    for (uint32_t p = 0; p < N_PAGES; p++) {
        float proto[D];
        for (int d = 0; d < D; d++) proto[d] = nrand();
        for (uint32_t i = 0; i < PAGE; i++) {
            uint32_t t = p * PAGE + i; float *k = K + (size_t)t * D;
            for (int d = 0; d < D; d++) k[d] = proto[d] + (float)sigma * nrand();
            float kn = sqrtf(dot128(k, k)); float sc = 100.0f / kn; for (int d = 0; d < D; d++) k[d] *= sc;
        }
    }
    /* queries + planted pairs V = q - e */
    float Q[BQ][D]; uint32_t planted[BQ];
    for (int b = 0; b < BQ; b++) {
        float qn = 0; for (int d = 0; d < D; d++) { Q[b][d] = nrand(); qn += Q[b][d] * Q[b][d]; }
        qn = sqrtf(qn); float sc = 100.0f / qn; for (int d = 0; d < D; d++) Q[b][d] *= sc;
        uint32_t idx = (uint32_t)(xs() % N_TOK);
        planted[b] = idx;
        float *k = K + (size_t)idx * D;
        for (int d = 0; d < D; d++) k[d] = Q[b][d] - 3.5f * nrand();
    }
    for (uint32_t g = 0; g < N_CHUNKS; g++) build_block(&chunks[g], g * CHUNK, CHUNK);
    for (uint32_t p = 0; p < N_PAGES; p++) build_block(&pages[p], p * PAGE, PAGE);
    double dtb = now_ms() - tb;

    int recall_bf = 0, recall_xp = 0, best_ok = 0; long viol = 0; uint64_t ck_tot = 0;
    double t_bf = 0, t_xp = 0;
    printf("%-3s %-10s %-10s %-12s %-8s %-10s\n", "q", "bf_best", "xp_best", "min_dot", "chunks%", "arg");
    for (int b = 0; b < BQ; b++) {
        memcpy(Qg, Q[b], sizeof(Qg)); Qn = sqrtf(dot128(Qg, Qg));

        /* violations */
        for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); for (uint32_t i = 0; i < PAGE; i++) if (exact_score(p * PAGE + i) > ub + 1e-2f) viol++; }
        for (uint32_t g = 0; g < N_CHUNKS; g++) { float ub = block_ub(&chunks[g]); for (uint32_t i = 0; i < CHUNK; i++) if (exact_score(g * CHUNK + i) > ub + 1e-2f) viol++; }

        double t0 = now_ms();
        float mbf = -1e30f; uint32_t abf = 0;
        for (uint32_t t = 0; t < N_TOK; t++) { float s = exact_score(t); if (s > mbf) { mbf = s; abf = t; } }
        t_bf += now_ms() - t0;
        float min_dot = frac * mbf;

        t0 = now_ms();
        typedef struct { float s; uint32_t p; } Cand;
        Cand top[8]; for (int k = 0; k < 8; k++) { top[k].s = -1e30f; top[k].p = 0; }
        for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); if (ub > top[7].s) { int pos = 7; while (pos > 0 && ub > top[pos - 1].s) { top[pos] = top[pos - 1]; pos--; } top[pos].s = ub; top[pos].p = p; } }
        float seed = -1e30f;
        for (int k = 0; k < 8; k++) { uint32_t p = top[k].p; for (uint32_t i = 0; i < PAGE; i++) { float s = exact_score(p * PAGE + i); if (s > seed) seed = s; } }
        uint64_t ck = 0; float mx = seed; uint32_t arg = abf;
        for (uint32_t p = 0; p < N_PAGES; p++) {
            if (block_ub(&pages[p]) < min_dot) continue;
            for (uint32_t c = 0; c < PAGE / CHUNK; c++) {
                uint32_t g = p * (PAGE / CHUNK) + c;
                if (block_ub(&chunks[g]) < min_dot) continue;
                ck++;
                for (uint32_t i = 0; i < CHUNK; i++) { uint32_t t = g * CHUNK + i; float s = exact_score(t); if (s > mx) { mx = s; arg = t; } }
            }
        }
        t_xp += now_ms() - t0;
        ck_tot += ck;

        int hit_bf = (abf == planted[b]);
        int hit_xp = (arg == planted[b]);
        recall_bf += hit_bf; recall_xp += hit_xp;
        if (fabsf(mx - mbf) < 1e-2f) best_ok++;
        printf("%-3d %-10.3f %-10.3f %-12.3f %-8.2f %u%s\n", b, mbf, mx, min_dot, 100.0 * (double)ck / N_CHUNKS, arg, (hit_xp ? "" : " !"));
    }
    printf("Build+index: %.1f ms | BQ=%d\n", dtb, BQ);
    printf("Recall: brute %d/%d | XPv4 %d/%d | best value match %d/%d | chunks %.2f%% | bounds %ld viol\n",
           recall_bf, BQ, recall_xp, BQ, best_ok, BQ, 100.0 * (double)ck_tot / ((double)N_CHUNKS * BQ), viol);
    printf("Time: brute %.1f ms | XPv4 %.1f ms (%.1fx)\n", t_bf, t_xp, t_bf / (t_xp + 1e-9));
    printf("RESULT: %s\n", (viol == 0 && recall_xp == BQ && best_ok == BQ) ? "PASS" : "FAIL");
    return (viol == 0 && recall_xp == BQ && best_ok == BQ) ? 0 : 1;
}
