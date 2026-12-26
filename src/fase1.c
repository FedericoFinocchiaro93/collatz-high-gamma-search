/*
 * fase1.c - fascio molto largo sui primi livelli dell'albero inverso, con interi nativi
 * a 128 bit (16 byte per numero invece di ~220). Stessa chiave di collatz_gamma.c:
 *   log2(m) - potenzialita'(m mod 3^K) * log2(3).
 * Alla fine salva i W2 nodi migliori del livello L1 in un file di semi, da cui
 * collatz_gamma.c puo' ripartire per i livelli profondi.
 *
 * Uso: fase1 W L1 W2 file_semi [K]
 * Compilazione: gcc -O3 -march=native fase1.c -o fase1 -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
typedef unsigned __int128 u128;

static unsigned char *pot; static uint32_t MK = 1;
static void build_pot(int K) {
    unsigned char *prev = calloc(1, 1); uint32_t Mp = 1;
    for (int j = 1; j <= K; j++) {
        uint32_t M = Mp * 3; unsigned char *cur = malloc(M);
        for (uint32_t r = 0; r < M; r++) {
            unsigned char v = prev[(uint32_t)((2ull * r) % Mp)];
            if (r % 3 == 2) { unsigned char w = 1 + prev[(uint32_t)(((2ull * r - 1) / 3) % Mp)]; if (w > v) v = w; }
            cur[r] = v;
        }
        free(prev); prev = cur; Mp = M;
    }
    pot = prev; MK = Mp;
}
static uint64_t two64modMK;
static inline uint32_t modMK(u128 m) {
    uint64_t hi = (uint64_t)(m >> 64), lo = (uint64_t)m;
    return (uint32_t)(((hi % MK) * two64modMK + lo % MK) % MK);
}
static inline double lg2(u128 m) {
    uint64_t hi = (uint64_t)(m >> 64);
    if (hi) { int z = __builtin_clzll(hi); int sh = 64 - z; return sh + log2((double)(uint64_t)(m >> sh)); }
    return log2((double)(uint64_t)m);
}
static void to_dec(u128 m, char *out) {
    char buf[64]; int p = 0;
    if (m == 0) buf[p++] = '0';
    while (m) { buf[p++] = '0' + (int)(m % 10); m /= 10; }
    for (int i = 0; i < p; i++) out[i] = buf[p-1-i];
    out[p] = 0;
}
static uint64_t rs = 88172645463325252ull;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }

/* quickselect su coppie (chiave, valore): i k piu' piccoli finiscono in [0,k) */
static void select_k(float *key, u128 *val, long lo, long hi, long k) {
    while (hi - lo > 1) {
        float piv = key[lo + rnd() % (hi - lo)];
        long i = lo, j = hi - 1;
        while (i <= j) {
            while (key[i] < piv) i++;
            while (key[j] > piv) j--;
            if (i <= j) { float tk = key[i]; key[i] = key[j]; key[j] = tk;
                          u128 tv = val[i]; val[i] = val[j]; val[j] = tv; i++; j--; }
        }
        if (k <= j) hi = j + 1; else if (k >= i) lo = i; else return;
    }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "uso: %s W L1 W2 file_semi [K]\n", argv[0]); return 1; }
    long W = atol(argv[1]); int L1 = atoi(argv[2]); long W2 = atol(argv[3]);
    const char *fn = argv[4]; int K = argc > 5 ? atoi(argv[5]) : 16;
    build_pot(K);
    two64modMK = (uint64_t)(((u128)1 << 64) % MK);
    const double l3 = log2(3.0); const u128 LIM = (u128)1 << 126;

    u128 *cur = malloc(sizeof(u128) * 2 * W), *nxt = malloc(sizeof(u128) * 2 * W);
    float *key = malloc(sizeof(float) * 2 * W);
    if (!cur || !nxt || !key) { fprintf(stderr, "memoria insufficiente\n"); return 1; }
    long nc = 1; cur[0] = 1;
    double best = 0; int bestd = 0; u128 bestn = 0; long overflow = 0;
    clock_t t0 = clock();
    for (int d = 1; d <= L1; d++) {
        long nn = 0;
        for (long i = 0; i < nc; i++) {
            u128 m = cur[i];
            if (m < LIM) nxt[nn++] = m << 1; else overflow++;
            if (m > 2 && (2 * m - 1) % 3 == 0) nxt[nn++] = (2 * m - 1) / 3;
        }
        if (nn > W) {
            for (long i = 0; i < nn; i++) key[i] = (float)(lg2(nxt[i]) - pot[modMK(nxt[i])] * l3);
            select_k(key, nxt, 0, nn, W); nn = W;
        }
        u128 *s = cur; cur = nxt; nxt = s;   /* entrambi hanno 2W posti */
        nc = nn;
        u128 mn = cur[0]; for (long i = 1; i < nc; i++) if (cur[i] < mn) mn = cur[i];
        if (mn > 1) { double g = d / (lg2(mn) * log(2.0)); if (g > best) { best = g; bestd = d; bestn = mn; } }
        if (d % 100 == 0) { printf("livello %d  min %.1f bit  miglior gamma %.6f (livello %d)  %.0f s\n",
                                   d, lg2(mn), best, bestd, (double)(clock() - t0) / CLOCKS_PER_SEC); fflush(stdout); }
    }
    char dec[64]; to_dec(bestn, dec);
    printf("fase 1: miglior gamma %.6f al livello %d, numero %s, scartati per overflow %ld\n", best, bestd, dec, overflow);
    /* semi: i W2 migliori per chiave al livello L1 */
    for (long i = 0; i < nc; i++) key[i] = (float)(lg2(cur[i]) - pot[modMK(cur[i])] * l3);
    if (W2 < nc) select_k(key, cur, 0, nc, W2); else W2 = nc;
    FILE *f = fopen(fn, "w");
    fprintf(f, "%d %ld\n", L1, W2);
    for (long i = 0; i < W2; i++) { to_dec(cur[i], dec); fprintf(f, "%s\n", dec); }
    fclose(f);
    printf("salvati %ld semi del livello %d in %s\n", W2, L1, fn);
    return 0;
}
