/*
 * collatz_gamma.c - cerca numeri con Gamma alto (definizione di Roosendaal:
 *   Gamma(N) = passi pari fino a 1 / ln N).
 * Metodo: ricerca a fascio all'indietro nell'albero della mappa compressa
 *   T(n) = n/2 (pari), (3n+1)/2 (dispari).
 * Predecessori di m: 2m sempre; (2m-1)/3 se intero e m > 2.
 * Tutti i nodi al livello d hanno esattamente d passi pari.
 *
 * Novita': previsione. Un nodo m puo' fare un passo (2m-1)/3 solo se m = 2 mod 3, e il
 *   massimo numero di tali passi nei prossimi K livelli dipende solo da m mod 3^K.
 *   Una tabella precalcolata da' questa "potenzialita'" e il fascio tiene i nodi con
 *   log2(m) - potenzialita' * log2(3) piu' piccolo, invece dei semplici m piu' piccoli.
 *
 * Novita' 2: selezione di Boltzmann. Alla chiave si aggiunge un rumore di Gumbel di
 *   temperatura T (in bit): i W nodi tenuti sono un campione con probabilita'
 *   proporzionale a 2^(-chiave/T). Pochi "esploratori" sopravvivono alle colline che
 *   una soglia rigida taglierebbe. T = 0 riporta al metodo precedente.
 *
 * Novita' 3: ripartenza da semi. Con file_semi (scritto da fase1.c) il fascio parte dal
 *   livello indicato nel file, con i numeri del file, invece che da 1.
 *
 * Novita' 4: con file_minimi, a ogni livello scrive "livello numero" del nodo piu'
 *   piccolo, per confrontare la forza (5*dispari - 3*pari) con le tabelle note.
 *
 * Uso:  collatz_gamma W D [frazione_casuale] [seme] [K] [T] [file_semi] [file_minimi]
 *   W   larghezza del fascio (es. 200000)
 *   D   profondita' massima (es. 20000)
 *   frazione_casuale  quota del fascio scelta a caso invece che tra i piu' piccoli (es. 0.1)
 *   seme  seme del generatore casuale (usa semi diversi per piu' istanze)
 *   K     livelli di previsione, 0-18 (predefinito 16; 0 = vecchio metodo)
 *   T     temperatura in bit (predefinito 0 = soglia rigida; nei test non ha aiutato)
 * Il miglior risultato viene scritto in best_gamma_<seme>.txt e verificato in avanti.
 *
 * Compilazione:  gcc -O3 -march=native collatz_gamma.c -o collatz_gamma -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
static double wall(void){
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock()/CLOCKS_PER_SEC;
#endif
}

static int L;                 /* limb da 32 bit per numero */
typedef uint32_t limb;

static int nlimbs(const limb *a) { int i = L; while (i > 0 && a[i-1] == 0) i--; return i; }

static double log2_big(const limb *a) {
    int n = nlimbs(a);
    if (n == 0) return -1;
    double top = a[n-1];
    if (n >= 2) top = top * 4294967296.0 + a[n-2];
    if (n >= 3) top = top * 4294967296.0 + a[n-3];
    int used = n >= 3 ? 3 : n;
    return log2(top) + 32.0 * (n - used);
}

/* dst = 2*src ; ritorna 0 se overflow */
static int dbl(limb *dst, const limb *src) {
    uint32_t carry = 0;
    for (int i = 0; i < L; i++) { uint32_t v = src[i]; dst[i] = (v << 1) | carry; carry = v >> 31; }
    return carry == 0;
}

/* dst = (2*src - 1)/3 se divisibile; ritorna 1 se ok */
static int pred3(limb *dst, const limb *src) {
    limb t[1024];
    if (!dbl(t, src)) return 0;
    /* t -= 1 */
    for (int i = 0; i < L; i++) { if (t[i]) { t[i]--; break; } t[i] = 0xFFFFFFFFu; }
    uint64_t r = 0;
    for (int i = L - 1; i >= 0; i--) { uint64_t cur = (r << 32) | t[i]; dst[i] = (limb)(cur / 3); r = cur % 3; }
    return r == 0;
}

static int is_small(const limb *a, uint32_t v) { if (a[0] > v) return 0; for (int i = 1; i < L; i++) if (a[i]) return 0; return 1; }

static void to_dec(const limb *a, char *out) {
    limb t[1024]; memcpy(t, a, L * sizeof(limb));
    char buf[40000]; int p = 0;
    while (nlimbs(t) > 0) {
        uint64_t r = 0;
        for (int i = L - 1; i >= 0; i--) { uint64_t cur = (r << 32) | t[i]; t[i] = (limb)(cur / 1000000000u); r = cur % 1000000000u; }
        for (int k = 0; k < 9; k++) { buf[p++] = '0' + r % 10; r /= 10; }
    }
    while (p > 1 && buf[p-1] == '0') p--;
    if (p == 0) buf[p++] = '0';
    for (int i = 0; i < p; i++) out[i] = buf[p-1-i];
    out[p] = 0;
}

/* verifica in avanti: conta i passi pari della sequenza standard fino a 1 */
static long forward_even_steps(const limb *a0) {
    int LL = L + 64;               /* spazio extra per la salita */
    limb *a = calloc(LL, sizeof(limb)); memcpy(a, a0, L * sizeof(limb));
    long even = 0;
    for (;;) {
        int n = LL; while (n > 0 && a[n-1] == 0) n--;
        if (n == 1 && a[0] == 1) break;
        if (a[0] & 1) {            /* a = 3a + 1 */
            uint64_t c = 1;
            for (int i = 0; i < LL; i++) { uint64_t v = (uint64_t)a[i] * 3 + c; a[i] = (limb)v; c = v >> 32; }
            if (c) { free(a); return -1; }
        } else {                   /* a = a/2 */
            for (int i = 0; i < LL; i++) a[i] = (a[i] >> 1) | (i + 1 < LL ? a[i+1] << 31 : 0);
            even++;
        }
    }
    free(a);
    return even;
}

static unsigned char *pot = NULL;   /* tabella delle potenzialita' per m mod 3^K */
static uint32_t MK = 1;
static uint32_t mod_small(const limb *a, uint32_t M) {
    uint64_t r = 0;
    for (int i = L - 1; i >= 0; i--) r = ((r << 32) | a[i]) % M;
    return (uint32_t)r;
}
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
static double *key;
static int *idx;
static uint64_t rng_state;
static uint64_t rnd(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }

/* quickselect: porta in idx[0..k-1] gli indici con chiave piu' piccola */
static void select_k(int lo, int hi, int k) {
    while (hi - lo > 1) {
        double piv = key[idx[lo + rnd() % (hi - lo)]];
        int i = lo, j = hi - 1;
        while (i <= j) {
            while (key[idx[i]] < piv) i++;
            while (key[idx[j]] > piv) j--;
            if (i <= j) { int t = idx[i]; idx[i] = idx[j]; idx[j] = t; i++; j--; }
        }
        if (k <= j) hi = j + 1; else if (k >= i) lo = i; else return;
    }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);   /* avanzamento visibile subito */
    if (argc < 3) { fprintf(stderr, "uso: %s W D [frazione_casuale] [seme]\n", argv[0]); return 1; }
    int W = atoi(argv[1]); int D = atoi(argv[2]);
    double rfrac = argc > 3 ? atof(argv[3]) : 0.0;
    uint64_t seed = argc > 4 ? strtoull(argv[4], 0, 10) : 1;
    int K = argc > 5 ? atoi(argv[5]) : 16;
    if (K < 0) K = 0;
    if (K > 18) K = 18;
    double TEMP = argc > 6 ? atof(argv[6]) : 0.0;
    printf("temperatura: %.3f bit\n", TEMP);
    if (K > 0) { build_pot(K); printf("previsione: %d livelli (tabella da %u voci)\n", K, MK); }
    rng_state = seed * 0x9E3779B97F4A7C15ull + 1;
    /* i numeri del fascio hanno circa D/20 bit (+ margine per la previsione); quelli che
       non entrano vengono scartati, mai calcolati male */
    L = (D / 20 + 96) / 32 + 1; if (L > 1000) L = 1000;

    limb *cur = calloc((size_t)2 * W * L, sizeof(limb));
    limb *nxt = calloc((size_t)2 * W * L, sizeof(limb));
    limb *tmp = calloc((size_t)2 * W * L, sizeof(limb));   /* scambiato con nxt: servono 2W posti */
    key = malloc(sizeof(double) * 2 * W); idx = malloc(sizeof(int) * 2 * W);
    unsigned char *okk = malloc((size_t)2 * W); int *pos = malloc(sizeof(int) * 2 * (size_t)W);
    if (!okk || !pos) { fprintf(stderr, "memoria insufficiente, riduci W\n"); return 1; }
    if (!cur || !nxt || !tmp || !key || !idx) { fprintf(stderr, "memoria insufficiente, riduci W\n"); return 1; }

    int ncur = 1; cur[0] = 1; int d0 = 1;
    if (argc > 7 && strcmp(argv[7], "-") != 0) {
        FILE *fs = fopen(argv[7], "r");
        if (!fs) { fprintf(stderr, "non trovo %s\n", argv[7]); return 1; }
        int lev; long cnt; if (fscanf(fs, "%d %ld", &lev, &cnt) != 2) { fprintf(stderr, "file semi non valido\n"); return 1; }
        char line[200]; ncur = 0;
        while (ncur < W && fscanf(fs, "%199s", line) == 1) {
            limb *m = cur + (size_t)ncur * L; memset(m, 0, L * sizeof(limb));
            for (char *c = line; *c; c++) {           /* m = m*10 + cifra */
                uint64_t carry = (uint64_t)(*c - '0');
                for (int i = 0; i < L; i++) { uint64_t v = (uint64_t)m[i] * 10 + carry; m[i] = (limb)v; carry = v >> 32; }
            }
            ncur++;
        }
        fclose(fs); d0 = lev + 1;
        printf("ripartenza: %d semi dal livello %d\n", ncur, lev);
    }
    double best = 0; int bestd = 0; limb *bestn = calloc(L, sizeof(limb));
    char fname[64]; sprintf(fname, "best_gamma_%llu.txt", (unsigned long long)seed);
    double t0 = wall();
    FILE *fmin = (argc > 8) ? fopen(argv[8], "w") : NULL;
    char *decmin = malloc(40000);

    for (int d = d0; d <= D; d++) {
        /* figli in parallelo, nello stesso ordine della versione a un core:
           ogni nodo scrive nei suoi due posti, poi si compatta in ordine */
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < ncur; i++) {
            limb *m = cur + (size_t)i * L;
            limb *a = tmp + (size_t)(2 * i) * L, *b = tmp + (size_t)(2 * i + 1) * L;
            okk[2 * i] = (unsigned char)dbl(a, m);
            okk[2 * i + 1] = (unsigned char)(!is_small(m, 2) && pred3(b, m));
        }
        int nn = 0;
        for (int i = 0; i < 2 * ncur; i++) if (okk[i]) pos[i] = nn++;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < 2 * ncur; i++)
            if (okk[i]) memcpy(nxt + (size_t)pos[i] * L, tmp + (size_t)i * L, L * sizeof(limb));
        if (nn == 0) break;
        if (nn > W) {
            const double l3 = log2(3.0);
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < nn; i++) {
                limb *m = nxt + (size_t)i * L;
                key[i] = log2_big(m) - (K > 0 ? pot[mod_small(m, MK)] * l3 : 0.0);
                idx[i] = i;
            }
            for (int i = 0; i < nn; i++) {
                if (TEMP > 0) {   /* rumore di Gumbel: -T*ln(-ln U) con U uniforme in (0,1) */
                    double u = ((rnd() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
                    key[i] += TEMP * log(-log(u));
                }
                idx[i] = i;
            }
            int keep_small = (int)(W * (1.0 - rfrac));
            select_k(0, nn, keep_small);
            /* il resto del fascio: scelto a caso tra gli scartati */
            for (int i = keep_small; i < W; i++) {
                int j = i + (int)(rnd() % (uint64_t)(nn - i));
                int t = idx[i]; idx[i] = idx[j]; idx[j] = t;
            }
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < W; i++) memcpy(tmp + (size_t)i * L, nxt + (size_t)idx[i] * L, L * sizeof(limb));
            limb *s = nxt; nxt = tmp; tmp = s; nn = W;   /* tmp ha solo W posti: vedi allocazione */
        }
        limb *s = cur; cur = nxt; nxt = s; ncur = nn;

        int bi = -1; double bl = 1e300;
        #pragma omp parallel
        {
            int tbi = -1; double tbl = 1e300;
            #pragma omp for schedule(static) nowait
            for (int i = 0; i < ncur; i++) { double l = log2_big(cur + (size_t)i * L); if (l < tbl) { tbl = l; tbi = i; } }
            #pragma omp critical
            { if (tbi >= 0 && (tbl < bl || (tbl == bl && tbi < bi))) { bl = tbl; bi = tbi; } }
        }
        if (fmin && bi >= 0) { to_dec(cur + (size_t)bi * L, decmin); fprintf(fmin, "%d %s\n", d, decmin); }
        if (bl > 0) {
            double g = d / (bl * log(2.0));
            if (g > best) { best = g; bestd = d; memcpy(bestn, cur + (size_t)bi * L, L * sizeof(limb)); }
        }
        if (d % 1000 == 0) {
            printf("livello %6d  min %5.0f bit  miglior gamma %.6f (livello %d)  %.0f s\n",
                   d, bl, best, bestd, wall() - t0);
            fflush(stdout);
        }
    }

    if (fmin) fclose(fmin);
    char *dec = malloc(40000); to_dec(bestn, dec);
    long ev = forward_even_steps(bestn);
    double lg = log2_big(bestn) * log(2.0);
    printf("\nMIGLIORE: gamma %.6f, passi pari %d, %zu cifre\n", best, bestd, strlen(dec));
    printf("verifica in avanti: passi pari %ld -> gamma %.6f %s\n", ev, ev / lg, ev == bestd ? "OK" : "DISCORDANZA!");
    printf("%s\n", dec);
    FILE *f = fopen(fname, "w");
    if (f) { fprintf(f, "gamma %.6f\npassi_pari %d\nverifica %ld\nW %d D %d frazione %.3f seme %llu K %d\n%s\n",
                     best, bestd, ev, W, D, rfrac, (unsigned long long)seed, K, dec); fclose(f); }
    return 0;
}
