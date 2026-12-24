/* Screening-dynamics pilot sampler, written for this pilot.
 * Naturally labelled posets (relations only i<j), corrected addable /
 * remove-cover Metropolis-Hastings kernel, generalised action
 * S = c1*N1 + c2*N2 + c3*N3 + c4*N4 where Nk counts relations whose
 * open interval contains k-1 elements (N1 = links). Weight exp(S);
 * the overall strength is folded into the coefficients c.
 * Move type is chosen with probability 1/2 each; an empty branch
 * self-loops (the coin is not redrawn). Hastings factors are
 * n_addable(x)/n_links(y) for additions and n_links(x)/n_addable(y)
 * for removals.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#ifndef MAXN
#define MAXN 128
#endif
#ifndef WORDS
#define WORDS 2
#endif

static int N;
static double C1, C2, C3, C4;
static uint64_t FUT[MAXN][WORDS], PAST[MAXN][WORDS];
static uint64_t CFUT[MAXN][WORDS], CPAST[MAXN][WORDS];
static int links_list[MAXN * MAXN], addable_list[MAXN * MAXN];
static int clinks_list[MAXN * MAXN], caddable_list[MAXN * MAXN];

static uint64_t rng_state[4];
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t rng_next(void) {
    uint64_t result = rotl(rng_state[1] * 5, 7) * 9;
    uint64_t t = rng_state[1] << 17;
    rng_state[2] ^= rng_state[0];
    rng_state[3] ^= rng_state[1];
    rng_state[1] ^= rng_state[2];
    rng_state[0] ^= rng_state[3];
    rng_state[2] ^= t;
    rng_state[3] = rotl(rng_state[3], 45);
    return result;
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; i++) rng_state[i] = splitmix64(&x);
}
static double rng_double(void) { return (rng_next() >> 11) * (1.0 / 9007199254740992.0); }
static int rng_below(int n) {
    uint64_t x = rng_next();
    __uint128_t m = (__uint128_t)x * (uint64_t)n;
    uint64_t l = (uint64_t)m;
    if (l < (uint64_t)n) {
        uint64_t t = (uint64_t)(-n) % (uint64_t)n;
        while (l < t) { x = rng_next(); m = (__uint128_t)x * (uint64_t)n; l = (uint64_t)m; }
    }
    return (int)(m >> 64);
}

static inline int getbit(uint64_t M[MAXN][WORDS], int i, int j) {
    return (int)((M[i][j >> 6] >> (j & 63)) & 1ULL);
}
static inline void setbit(uint64_t M[MAXN][WORDS], int i, int j) {
    M[i][j >> 6] |= 1ULL << (j & 63);
}
static inline void clrbit(uint64_t M[MAXN][WORDS], int i, int j) {
    M[i][j >> 6] &= ~(1ULL << (j & 63));
}

/* Returns action; fills related/link/addable counts and lists. */
static double compute(uint64_t fut[MAXN][WORDS], uint64_t past[MAXN][WORDS],
                      long *n_related, int *n_links, int *n_addable,
                      int *links_out, int *addable_out, long nk_out[4]) {
    long Nk[4] = {0, 0, 0, 0};
    long rel = 0;
    int nl = 0, na = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (!getbit(fut, i, j)) {
                int addable = 1;
                for (int w = 0; w < WORDS; w++) {
                    if ((past[i][w] & ~past[j][w]) || (fut[j][w] & ~fut[i][w])) {
                        addable = 0; break;
                    }
                }
                if (addable) { if (addable_out) addable_out[na] = i * MAXN + j; na++; }
                continue;
            }
            rel++;
            int cnt = 0;
            for (int w = 0; w < WORDS && cnt <= 3; w++)
                cnt += __builtin_popcountll(fut[i][w] & past[j][w]);
            if (cnt <= 3) Nk[cnt]++;
            if (cnt == 0) { if (links_out) links_out[nl] = i * MAXN + j; nl++; }
        }
    }
    *n_related = rel; *n_links = nl; *n_addable = na;
    if (nk_out) memcpy(nk_out, Nk, sizeof(Nk));
    return C1 * Nk[0] + C2 * Nk[1] + C3 * Nk[2] + C4 * Nk[3];
}

static int height_of(uint64_t fut[MAXN][WORDS]) {
    int rank[MAXN], h = 0;
    for (int j = 0; j < N; j++) {
        int r = 1;
        for (int i = 0; i < j; i++)
            if (getbit(fut, i, j) && rank[i] + 1 > r) r = rank[i] + 1;
        rank[j] = r;
        if (r > h) h = r;
    }
    return h;
}

static void init_state(const char *init) {
    memset(FUT, 0, sizeof(FUT)); memset(PAST, 0, sizeof(PAST));
    if (strcmp(init, "chain") == 0) {
        for (int i = 0; i < N; i++)
            for (int j = i + 1; j < N; j++) { setbit(FUT, i, j); setbit(PAST, j, i); }
    } else if (strcmp(init, "empty") != 0) {
        fprintf(stderr, "unknown init %s\n", init); exit(2);
    }
}

static void write_snapshot(FILE *snap, long step) {
    fprintf(snap, "SNAP %ld\n", step);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) fputc(getbit(FUT, i, j) ? '1' : '0', snap);
        fputc('\n', snap);
    }
}

int main(int argc, char **argv) {
    N = 64;
    C1 = C2 = C3 = C4 = 0.0;
    uint64_t seed = 1;
    long proposals = 100000, burnin = 0, record_every = 10000, snapshot_every = 0;
    const char *init = "empty", *out_path = NULL, *snap_path = NULL;
    for (int a = 1; a < argc; a++) {
        if (a + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[a]); return 2; }
        if (!strcmp(argv[a], "--n")) N = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--c1")) C1 = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c2")) C2 = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c3")) C3 = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c4")) C4 = atof(argv[++a]);
        else if (!strcmp(argv[a], "--seed")) seed = strtoull(argv[++a], NULL, 10);
        else if (!strcmp(argv[a], "--proposals")) proposals = atol(argv[++a]);
        else if (!strcmp(argv[a], "--burnin")) burnin = atol(argv[++a]);
        else if (!strcmp(argv[a], "--record-every")) record_every = atol(argv[++a]);
        else if (!strcmp(argv[a], "--snapshot-every")) snapshot_every = atol(argv[++a]);
        else if (!strcmp(argv[a], "--init")) init = argv[++a];
        else if (!strcmp(argv[a], "--out")) out_path = argv[++a];
        else if (!strcmp(argv[a], "--snapshots")) snap_path = argv[++a];
        else { fprintf(stderr, "unknown option %s\n", argv[a]); return 2; }
    }
    if (N < 2 || N > MAXN || N > WORDS * 64) {
        fprintf(stderr, "N=%d outside compiled range (MAXN=%d WORDS=%d)\n", N, MAXN, WORDS);
        return 2;
    }
    if (proposals <= 0 || record_every <= 0 || burnin < 0 || burnin >= proposals) {
        fprintf(stderr, "bad proposals/burnin/record-every\n"); return 2;
    }
    rng_seed(seed);
    init_state(init);
    FILE *out = out_path ? fopen(out_path, "w") : stdout;
    if (!out) { perror("fopen out"); return 2; }
    FILE *snap = NULL;
    if (snap_path) {
        snap = fopen(snap_path, "w");
        if (!snap) { perror("fopen snapshots"); return 2; }
    }
    fprintf(out, "proposal,action,ordering_fraction,n_related,n1,n2,n3,n4,height,accepted_cum\n");
    long rel, nk[4]; int nl, na;
    double S = compute(FUT, PAST, &rel, &nl, &na, links_list, addable_list, nk);
    long accepted = 0;
    for (long step = 1; step <= proposals; step++) {
        int do_add = rng_double() < 0.5;
        if (do_add && na > 0) {
            int code = addable_list[rng_below(na)];
            int i = code / MAXN, j = code % MAXN;
            memcpy(CFUT, FUT, sizeof(FUT)); memcpy(CPAST, PAST, sizeof(PAST));
            setbit(CFUT, i, j); setbit(CPAST, j, i);
            long crel, cnk[4]; int cnl, cna;
            double cS = compute(CFUT, CPAST, &crel, &cnl, &cna, clinks_list, caddable_list, cnk);
            double log_acc = (cS - S) + log((double)na) - log((double)cnl);
            if (log_acc >= 0 || rng_double() < exp(log_acc)) {
                memcpy(FUT, CFUT, sizeof(FUT)); memcpy(PAST, CPAST, sizeof(PAST));
                memcpy(links_list, clinks_list, sizeof(links_list));
                memcpy(addable_list, caddable_list, sizeof(addable_list));
                S = cS; rel = crel; nl = cnl; na = cna; memcpy(nk, cnk, sizeof(nk));
                accepted++;
            }
        } else if (!do_add && nl > 0) {
            int code = links_list[rng_below(nl)];
            int i = code / MAXN, j = code % MAXN;
            memcpy(CFUT, FUT, sizeof(FUT)); memcpy(CPAST, PAST, sizeof(PAST));
            clrbit(CFUT, i, j); clrbit(CPAST, j, i);
            long crel, cnk[4]; int cnl, cna;
            double cS = compute(CFUT, CPAST, &crel, &cnl, &cna, clinks_list, caddable_list, cnk);
            double log_acc = (cS - S) + log((double)nl) - log((double)cna);
            if (log_acc >= 0 || rng_double() < exp(log_acc)) {
                memcpy(FUT, CFUT, sizeof(FUT)); memcpy(PAST, CPAST, sizeof(PAST));
                memcpy(links_list, clinks_list, sizeof(links_list));
                memcpy(addable_list, caddable_list, sizeof(addable_list));
                S = cS; rel = crel; nl = cnl; na = cna; memcpy(nk, cnk, sizeof(nk));
                accepted++;
            }
        }
        if (step > burnin && step % record_every == 0) {
            double ford = 2.0 * (double)rel / ((double)N * (N - 1));
            fprintf(out, "%ld,%.10g,%.10g,%ld,%ld,%ld,%ld,%ld,%d,%ld\n",
                    step, S, ford, rel, nk[0], nk[1], nk[2], nk[3],
                    height_of(FUT), accepted);
        }
        if (snap && snapshot_every > 0 && step > burnin && step % snapshot_every == 0)
            write_snapshot(snap, step);
    }
    if (out != stdout) fclose(out);
    if (snap) fclose(snap);
    fprintf(stderr, "done N=%d init=%s accepted=%ld/%ld finalS=%.6g rel=%ld\n",
            N, init, accepted, proposals, S, rel);
    return 0;
}
