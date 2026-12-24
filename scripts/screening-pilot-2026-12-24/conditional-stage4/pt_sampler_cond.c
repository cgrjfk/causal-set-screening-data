/* Parallel tempering for screening-dynamics stage 2, written for this pilot.
 * Naturally labelled posets (relations only i<j). Replica r has weight
 * exp(lambda_r * S_unit(x)), S_unit = sum_k c_k N_k (target coefficients c).
 * Within-replica kernel: corrected addable / remove-cover MH (move type
 * 1/2 each, empty branch self-loops, Hastings n_a(x)/L(y) / L(x)/n_a(y)),
 * acceptance exp(lambda * dS_unit + log Hastings).
 * Swap of adjacent replicas i,j (configs x at i, y at j) accepted with
 * min(1, exp((lambda_i-lambda_j)*(S_unit(y)-S_unit(x)))) -- detailed
 * balance for the product measure. Walker labels follow configurations;
 * a round trip is a label reaching one ladder end after the other.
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
#define MAXR 64

static int N, R;
static long RLO = -1, RHI = -1; /* hard window on n_related, -1 = off */
static double C[4], LAM[MAXR], MU[MAXR];
static uint64_t FUT[MAXR][MAXN][WORDS], PAST[MAXR][MAXN][WORDS];
static uint64_t CFUT[MAXN][WORDS], CPAST[MAXN][WORDS];
static int links_list[MAXR][MAXN * MAXN], addable_list[MAXR][MAXN * MAXN];
static int clinks_list[MAXN * MAXN], caddable_list[MAXN * MAXN];
static long rel_[MAXR], nk_[MAXR][4];
static int nl_[MAXR], na_[MAXR], label_[MAXR];
static double Sunit_[MAXR];
static long swap_try[MAXR], swap_acc[MAXR];
static long accepted_[MAXR];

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
    rng_state[2] ^= rng_state[0]; rng_state[3] ^= rng_state[1];
    rng_state[1] ^= rng_state[2]; rng_state[0] ^= rng_state[3];
    rng_state[2] ^= t; rng_state[3] = rotl(rng_state[3], 45);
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
static inline void setbit(uint64_t M[MAXN][WORDS], int i, int j) { M[i][j >> 6] |= 1ULL << (j & 63); }
static inline void clrbit(uint64_t M[MAXN][WORDS], int i, int j) { M[i][j >> 6] &= ~(1ULL << (j & 63)); }

static double compute(uint64_t fut[MAXN][WORDS], uint64_t past[MAXN][WORDS],
                      long *n_related, int *n_links, int *n_addable,
                      int *links_out, int *addable_out, long nk_out[4]) {
    long Nk[4] = {0, 0, 0, 0}; long rel = 0; int nl = 0, na = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (!getbit(fut, i, j)) {
                int addable = 1;
                for (int w = 0; w < WORDS; w++)
                    if ((past[i][w] & ~past[j][w]) || (fut[j][w] & ~fut[i][w])) { addable = 0; break; }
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
    return C[0]*Nk[0] + C[1]*Nk[1] + C[2]*Nk[2] + C[3]*Nk[3];
}
static int height_of(uint64_t fut[MAXN][WORDS]) {
    int rank[MAXN], h = 0;
    for (int j = 0; j < N; j++) {
        int r = 1;
        for (int i = 0; i < j; i++)
            if (getbit(fut, i, j) && rank[i] + 1 > r) r = rank[i] + 1;
        rank[j] = r; if (r > h) h = r;
    }
    return h;
}
static void init_replica(int r, int chain) {
    memset(FUT[r], 0, sizeof(FUT[r])); memset(PAST[r], 0, sizeof(PAST[r]));
    if (chain)
        for (int i = 0; i < N; i++)
            for (int j = i + 1; j < N; j++) { setbit(FUT[r], i, j); setbit(PAST[r], j, i); }
    Sunit_[r] = compute(FUT[r], PAST[r], &rel_[r], &nl_[r], &na_[r],
                        links_list[r], addable_list[r], nk_[r]);
    label_[r] = r;
}
static void step_replica(int r) {
    int do_add = rng_double() < 0.5;
    if (do_add && na_[r] > 0) {
        int code = addable_list[r][rng_below(na_[r])];
        int i = code / MAXN, j = code % MAXN;
        memcpy(CFUT, FUT[r], sizeof(CFUT)); memcpy(CPAST, PAST[r], sizeof(CPAST));
        setbit(CFUT, i, j); setbit(CPAST, j, i);
        long crel, cnk[4]; int cnl, cna;
        double cS = compute(CFUT, CPAST, &crel, &cnl, &cna, clinks_list, caddable_list, cnk);
        double log_acc = (RLO >= 0 && (crel < RLO || crel > RHI)) ? -1e100 : LAM[r] * (cS - Sunit_[r]) + MU[r] * 1.0 + log((double)na_[r]) - log((double)cnl);
        if (log_acc >= 0 || rng_double() < exp(log_acc)) {
            memcpy(FUT[r], CFUT, sizeof(CFUT)); memcpy(PAST[r], CPAST, sizeof(CPAST));
            memcpy(links_list[r], clinks_list, sizeof(clinks_list));
            memcpy(addable_list[r], caddable_list, sizeof(caddable_list));
            Sunit_[r] = cS; rel_[r] = crel; nl_[r] = cnl; na_[r] = cna;
            memcpy(nk_[r], cnk, sizeof(cnk)); accepted_[r]++;
        }
    } else if (!do_add && nl_[r] > 0) {
        int code = links_list[r][rng_below(nl_[r])];
        int i = code / MAXN, j = code % MAXN;
        memcpy(CFUT, FUT[r], sizeof(CFUT)); memcpy(CPAST, PAST[r], sizeof(CPAST));
        clrbit(CFUT, i, j); clrbit(CPAST, j, i);
        long crel, cnk[4]; int cnl, cna;
        double cS = compute(CFUT, CPAST, &crel, &cnl, &cna, clinks_list, caddable_list, cnk);
        double log_acc = (RLO >= 0 && (crel < RLO || crel > RHI)) ? -1e100 : LAM[r] * (cS - Sunit_[r]) - MU[r] * 1.0 + log((double)nl_[r]) - log((double)cna);
        if (log_acc >= 0 || rng_double() < exp(log_acc)) {
            memcpy(FUT[r], CFUT, sizeof(CFUT)); memcpy(PAST[r], CPAST, sizeof(CPAST));
            memcpy(links_list[r], clinks_list, sizeof(clinks_list));
            memcpy(addable_list[r], caddable_list, sizeof(caddable_list));
            Sunit_[r] = cS; rel_[r] = crel; nl_[r] = cnl; na_[r] = cna;
            memcpy(nk_[r], cnk, sizeof(cnk)); accepted_[r]++;
        }
    }
}
static void swap_replicas(int a, int b) {
    static uint64_t tF[MAXN][WORDS], tP[MAXN][WORDS];
    static int tlist[MAXN * MAXN];
    memcpy(tF, FUT[a], sizeof(tF)); memcpy(FUT[a], FUT[b], sizeof(tF)); memcpy(FUT[b], tF, sizeof(tF));
    memcpy(tP, PAST[a], sizeof(tP)); memcpy(PAST[a], PAST[b], sizeof(tP)); memcpy(PAST[b], tP, sizeof(tP));
    memcpy(tlist, links_list[a], sizeof(tlist)); memcpy(links_list[a], links_list[b], sizeof(tlist)); memcpy(links_list[b], tlist, sizeof(tlist));
    memcpy(tlist, addable_list[a], sizeof(tlist)); memcpy(addable_list[a], addable_list[b], sizeof(tlist)); memcpy(addable_list[b], tlist, sizeof(tlist));
    long tl; int ti; double td;
    tl = rel_[a]; rel_[a] = rel_[b]; rel_[b] = tl;
    for (int k = 0; k < 4; k++) { tl = nk_[a][k]; nk_[a][k] = nk_[b][k]; nk_[b][k] = tl; }
    ti = nl_[a]; nl_[a] = nl_[b]; nl_[b] = ti;
    ti = na_[a]; na_[a] = na_[b]; na_[b] = ti;
    ti = label_[a]; label_[a] = label_[b]; label_[b] = ti;
    td = Sunit_[a]; Sunit_[a] = Sunit_[b]; Sunit_[b] = td;
}
int main(int argc, char **argv) {
    N = 64; R = 0;
    C[0] = C[1] = C[2] = C[3] = 0.0;
    uint64_t seed = 1;
    long sweeps = 100, burnin_sweeps = 0, steps_per_sweep = 1000;
    long record_every = 5, snapshot_every = 0; int snapshot_replica = -1;
    const char *init = "empty", *out_path = NULL, *snap_path = NULL, *lam_str = NULL, *mu_str = NULL, *init_file = NULL;
    for (int a = 1; a < argc; a++) {
        if (a + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[a]); return 2; }
        if (!strcmp(argv[a], "--n")) N = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--c1")) C[0] = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c2")) C[1] = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c3")) C[2] = atof(argv[++a]);
        else if (!strcmp(argv[a], "--c4")) C[3] = atof(argv[++a]);
        else if (!strcmp(argv[a], "--lambdas")) lam_str = argv[++a];
        else if (!strcmp(argv[a], "--mus")) mu_str = argv[++a];
        else if (!strcmp(argv[a], "--seed")) seed = strtoull(argv[++a], NULL, 10);
        else if (!strcmp(argv[a], "--sweeps")) sweeps = atol(argv[++a]);
        else if (!strcmp(argv[a], "--burnin-sweeps")) burnin_sweeps = atol(argv[++a]);
        else if (!strcmp(argv[a], "--steps-per-sweep")) steps_per_sweep = atol(argv[++a]);
        else if (!strcmp(argv[a], "--record-every")) record_every = atol(argv[++a]);
        else if (!strcmp(argv[a], "--snapshot-every")) snapshot_every = atol(argv[++a]);
        else if (!strcmp(argv[a], "--snapshot-replica")) snapshot_replica = atoi(argv[++a]);
        else if (!strcmp(argv[a], "--init")) init = argv[++a];
        else if (!strcmp(argv[a], "--init-file")) init_file = argv[++a];
        else if (!strcmp(argv[a], "--rlo")) RLO = atol(argv[++a]);
        else if (!strcmp(argv[a], "--rhi")) RHI = atol(argv[++a]);
        else if (!strcmp(argv[a], "--out")) out_path = argv[++a];
        else if (!strcmp(argv[a], "--snapshots")) snap_path = argv[++a];
        else { fprintf(stderr, "unknown option %s\n", argv[a]); return 2; }
    }
    if (!lam_str) { fprintf(stderr, "--lambdas required\n"); return 2; }
    {
        char buf[4096]; strncpy(buf, lam_str, sizeof(buf) - 1); buf[sizeof(buf)-1] = 0;
        char *tok = strtok(buf, ",");
        while (tok && R < MAXR) { LAM[R++] = atof(tok); tok = strtok(NULL, ","); }
    }
    if (mu_str) {
        char buf[4096]; strncpy(buf, mu_str, sizeof(buf) - 1); buf[sizeof(buf)-1] = 0;
        int rm = 0; char *tok = strtok(buf, ",");
        while (tok && rm < MAXR) { MU[rm++] = atof(tok); tok = strtok(NULL, ","); }
        if (rm != R) { fprintf(stderr, "mus length %d != lambdas %d\n", rm, R); return 2; }
    }
    if (N < 2 || N > MAXN || N > WORDS * 64 || R < 2) { fprintf(stderr, "bad N/R\n"); return 2; }
    rng_seed(seed);
    for (int r = 0; r < R; r++) {
        int chain = !strcmp(init, "chain") || (!strcmp(init, "mixed") && (r % 2));
        if (strcmp(init, "empty") && strcmp(init, "chain") && strcmp(init, "mixed") && strcmp(init, "file")) {
            fprintf(stderr, "unknown init %s\n", init); return 2;
        }
        init_replica(r, chain);
        if (!strcmp(init, "file")) {
            if (!init_file) { fprintf(stderr, "--init-file required\n"); return 2; }
            FILE *fh = fopen(init_file, "r");
            if (!fh) { perror("fopen init-file"); return 2; }
            char line[MAXN + 2];
            memset(FUT[r], 0, sizeof(FUT[r])); memset(PAST[r], 0, sizeof(PAST[r]));
            for (int i = 0; i < N; i++) {
                if (!fgets(line, sizeof(line), fh)) { fprintf(stderr, "init-file short\n"); return 2; }
                for (int j = 0; j < N; j++)
                    if (line[j] == '1') { setbit(FUT[r], i, j); setbit(PAST[r], j, i); }
            }
            fclose(fh);
            Sunit_[r] = compute(FUT[r], PAST[r], &rel_[r], &nl_[r], &na_[r],
                                links_list[r], addable_list[r], nk_[r]);
        }
    }
    FILE *out = out_path ? fopen(out_path, "w") : stdout;
    if (!out) { perror("fopen out"); return 2; }
    FILE *snap = NULL;
    if (snap_path) { snap = fopen(snap_path, "w"); if (!snap) { perror("fopen snap"); return 2; } }
    fprintf(out, "sweep,replica,lambda,mu,label,action_unit,ordering_fraction,n_related,n1,n2,n3,n4,height\n");
    int label_extreme[MAXR]; /* -1 none, 0 bottom, 1 top */
    long label_roundtrips[MAXR];
    for (int r = 0; r < R; r++) { label_extreme[r] = -1; label_roundtrips[r] = 0; }
    long total_roundtrips = 0;
    for (long sweep = 1; sweep <= sweeps; sweep++) {
        for (int r = 0; r < R; r++)
            for (long s = 0; s < steps_per_sweep; s++) step_replica(r);
        int parity = (int)(sweep % 2);
        for (int r = parity; r + 1 < R; r += 2) {
            swap_try[r]++;
            double log_acc = (LAM[r] - LAM[r+1]) * (Sunit_[r+1] - Sunit_[r]) + (MU[r] - MU[r+1]) * (double)(rel_[r+1] - rel_[r]);
            if (log_acc >= 0 || rng_double() < exp(log_acc)) {
                swap_replicas(r, r + 1); swap_acc[r]++;
            }
        }
        for (int r = 0; r < R; r++) {
            int lab = label_[r];
            if (r == 0) {
                if (label_extreme[lab] == 1) { label_roundtrips[lab]++; total_roundtrips++; }
                label_extreme[lab] = 0;
            } else if (r == R - 1) {
                if (label_extreme[lab] == 0) { label_roundtrips[lab]++; total_roundtrips++; }
                label_extreme[lab] = 1;
            }
        }
        if (sweep > burnin_sweeps && sweep % record_every == 0) {
            for (int r = 0; r < R; r++) {
                double ford = 2.0 * (double)rel_[r] / ((double)N * (N - 1));
                fprintf(out, "%ld,%d,%.10g,%.10g,%d,%.10g,%.10g,%ld,%ld,%ld,%ld,%ld,%d\n",
                        sweep, r, LAM[r], MU[r], label_[r], Sunit_[r], ford, rel_[r],
                        nk_[r][0], nk_[r][1], nk_[r][2], nk_[r][3], height_of(FUT[r]));
            }
        }
        if (snap && snapshot_every > 0 && sweep > burnin_sweeps && sweep % snapshot_every == 0) {
            /* snapshot_replica == -2: snapshot ALL replicas (stage4 MBAR) */
            int rlo = snapshot_replica == -2 ? 0 : (snapshot_replica >= 0 ? snapshot_replica : R - 1);
            int rhi = snapshot_replica == -2 ? R - 1 : rlo;
            for (int r = rlo; r <= rhi; r++) {
                fprintf(snap, "SNAP %ld %d %.10g %ld\n", sweep, r, MU[r], rel_[r]);
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < N; j++) fputc(getbit(FUT[r], i, j) ? '1' : '0', snap);
                    fputc('\n', snap);
                }
            }
        }
    }
    if (out != stdout) fclose(out);
    if (snap) fclose(snap);
    fprintf(stderr, "PT done N=%d R=%d init=%s sweeps=%ld steps/replica=%ld roundtrips=%ld\n",
            N, R, init, sweeps, sweeps * steps_per_sweep, total_roundtrips);
    fprintf(stderr, "swap_accept:");
    for (int r = 0; r + 1 < R; r++)
        fprintf(stderr, " %.3f", swap_try[r] ? (double)swap_acc[r] / swap_try[r] : 0.0);
    fprintf(stderr, "\nlabel_roundtrips:");
    for (int r = 0; r < R; r++) fprintf(stderr, " %ld", label_roundtrips[r]);
    fprintf(stderr, "\nwithin_accept:");
    for (int r = 0; r < R; r++)
        fprintf(stderr, " %.3f", (double)accepted_[r] / (sweeps * steps_per_sweep));
    fprintf(stderr, "\n");
    return 0;
}
