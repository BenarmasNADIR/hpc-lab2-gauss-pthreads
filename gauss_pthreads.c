/*
 * HPC Lab 2 - Part III : Gaussian elimination with partial pivoting (Ax = b)
 *                        sequential reference + POSIX threads versions.
 *
 * Usage : ./gauss <n> <threads> [block|cyclic|dynamic] [fused|basic] [reps]
 *         threads = 0  -> sequential reference version
 *
 *   distribution : how the rows of the active sub-matrix are shared
 *       block   : fixed contiguous blocks of n/P rows      (static)
 *       cyclic  : row i belongs to thread i mod P          (static)
 *       dynamic : chunks of DYN_CHUNK rows taken from a shared atomic counter
 *   synchronisation :
 *       basic   : pivot reduction under a mutex, 3 barriers per step
 *       fused   : next pivot search fused with the elimination, per-thread
 *                 candidates (double buffered), private row permutation,
 *                 1 barrier per step
 *
 * The matrix is random in [-1,1) and b = A * (1,...,1), so the exact solution
 * is x = 1; the program reports max|x_i - 1| and the relative residual.
 */
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _WIN32
#include <malloc.h>
#endif

#define CACHE_LINE 64
#define BS_BLOCK   64   /* block size of the parallel back-substitution    */
#define DYN_CHUNK  4    /* rows taken per atomic fetch in dynamic mode     */
#define SEED       20262027ULL

enum dist_t { DIST_BLOCK, DIST_CYCLIC, DIST_DYNAMIC };
enum sync_t { SYNC_FUSED, SYNC_BASIC };

/* one pivot candidate per thread, alone on its cache line (no false sharing) */
typedef struct {
    double val;
    int    idx;
    char   pad[CACHE_LINE - sizeof(double) - sizeof(int)];
} cand_t;

typedef struct {
    int  v;
    char pad[CACHE_LINE - sizeof(int)];
} counter_t;

/* ------------------------------------------------------------------ shared */
static int          n, P, ld;          /* order, #threads, row stride       */
static double      *Abuf;              /* augmented matrix [A | b], n x ld  */
static double     **R0;                /* initial row pointers              */
static double      *x;                 /* solution                          */
static enum dist_t  dist;
static enum sync_t  sync_mode;

static pthread_barrier_t bar;
static cand_t      *cand[2];           /* fused : candidates, double buffer */
static counter_t   *ctr;               /* dynamic : one counter per loop    */
static pthread_mutex_t gmax_lock = PTHREAD_MUTEX_INITIALIZER;
static double       gmax_val;          /* basic : global pivot              */
static int          gmax_idx;
static double       t_elim_end;

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void *xmalloc_aligned(size_t size)
{
#ifdef _WIN32
    void *p = _aligned_malloc(size, CACHE_LINE);
#else
    void *p = NULL;
    if (posix_memalign(&p, CACHE_LINE, size)) p = NULL;
#endif
    if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
    return p;
}

static void xfree_aligned(void *p)
{
#ifdef _WIN32
    _aligned_free(p);
#else
    free(p);
#endif
}

/* pivot order : larger |value| first, smallest row index on ties, so that
 * every version selects exactly the same pivot as the sequential one */
static inline int better(double v, int i, double bv, int bi)
{
    return v > bv || (v == bv && i < bi);
}

/* row_i <- row_i - l * row_k on columns k+1..n (b is column n) */
static inline void eliminate_row(double *restrict ri, const double *restrict pk,
                                 int k, int ncols)
{
    double l = ri[k] / pk[k];
    ri[k] = l;
    for (int j = k + 1; j < ncols; j++)
        ri[j] -= l * pk[j];
}

/* ------------------------------------------------ work distribution rows */
/* Rows of [first,last) handled by thread t are visited as ranges
 * start, start+step, ... < end. Static distributions yield one range, the
 * dynamic one keeps taking chunks from a shared counter. */
typedef struct {
    int first, last, t, done;
    int start, end, step;
    int *counter;
} rows_t;

static inline void rows_init(rows_t *r, int t, int first, int last, int *counter)
{
    r->first = first; r->last = last; r->t = t; r->done = 0;
    r->counter = counter;
}

static inline int rows_next(rows_t *r)
{
    if (r->done) return 0;
    switch (dist) {
    case DIST_BLOCK: {
        int lo = (int)((long long)r->t * n / P);
        int hi = (int)((long long)(r->t + 1) * n / P);
        r->start = lo > r->first ? lo : r->first;
        r->end   = hi < r->last  ? hi : r->last;
        r->step  = 1;
        r->done  = 1;
        return r->start < r->end;
    }
    case DIST_CYCLIC:
        r->start = r->first + ((r->t - r->first % P) % P + P) % P;
        r->end   = r->last;
        r->step  = P;
        r->done  = 1;
        return r->start < r->end;
    default: {
        int s = __atomic_fetch_add(r->counter, DYN_CHUNK, __ATOMIC_RELAXED);
        r->start = r->first + s;
        if (r->start >= r->last) { r->done = 1; return 0; }
        r->end  = r->start + DYN_CHUNK;
        if (r->end > r->last) r->end = r->last;
        r->step = 1;
        return 1;
    }
    }
}

/* -------------------------------------------------------------- sequential */
static void gauss_seq(double **R)
{
    for (int k = 0; k < n - 1; k++) {
        int p = k;
        double pv = fabs(R[k][k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(R[i][k]);
            if (better(v, i, pv, p)) { pv = v; p = i; }
        }
        if (p != k) { double *tmp = R[k]; R[k] = R[p]; R[p] = tmp; }
        for (int i = k + 1; i < n; i++)
            eliminate_row(R[i], R[k], k, n + 1);
    }
    t_elim_end = now();
    for (int i = n - 1; i >= 0; i--) {
        const double *ri = R[i];
        double s = ri[n];
        for (int j = i + 1; j < n; j++) s -= ri[j] * x[j];
        x[i] = s / ri[i];
    }
}

/* ------------------------------------------- parallel back-substitution */
/* Blocks of BS_BLOCK unknowns from the bottom : thread 0 solves the small
 * triangular diagonal block, then all threads update b for the rows above. */
static void back_subst_par(int t, double **R)
{
    int nb = 0;
    for (int hi = n; hi > 0; hi -= BS_BLOCK, nb++) {
        int lo = hi > BS_BLOCK ? hi - BS_BLOCK : 0;
        if (t == 0)
            for (int i = hi - 1; i >= lo; i--) {
                const double *ri = R[i];
                double s = ri[n];
                for (int j = i + 1; j < hi; j++) s -= ri[j] * x[j];
                x[i] = s / ri[i];
            }
        pthread_barrier_wait(&bar);              /* x[lo..hi) published  */

        rows_t it;
        rows_init(&it, t, 0, lo, &ctr[2 * n + nb].v);
        while (rows_next(&it))
            for (int r = it.start; r < it.end; r += it.step) {
                double *rr = R[r];
                double s = 0.0;
                for (int j = lo; j < hi; j++) s += rr[j] * x[j];
                rr[n] -= s;
            }
        pthread_barrier_wait(&bar);              /* b updated            */
    }
}

/* ----------------------------------------------- parallel : fused version */
static void *worker_fused(void *arg)
{
    int t = (int)(intptr_t)arg;
    double **R = malloc(n * sizeof *R);          /* private permutation  */
    memcpy(R, R0, n * sizeof *R);
    rows_t it;

    /* candidates for the first pivot (column 0) */
    double bv = -1.0;
    int    bi = -1;
    rows_init(&it, t, 0, n, &ctr[0].v);
    while (rows_next(&it))
        for (int i = it.start; i < it.end; i += it.step) {
            double v = fabs(R[i][0]);
            if (better(v, i, bv, bi)) { bv = v; bi = i; }
        }
    cand[0][t].val = bv;
    cand[0][t].idx = bi;
    pthread_barrier_wait(&bar);

    for (int k = 0; k < n - 1; k++) {
        /* every thread reduces the P candidates itself : same pivot
         * everywhere, no serial section and no extra barrier */
        const cand_t *c = cand[k & 1];
        int    p  = c[0].idx;
        double pv = c[0].val;
        for (int s = 1; s < P; s++)
            if (better(c[s].val, c[s].idx, pv, p)) {
                pv = c[s].val; p = c[s].idx;
            }
        /* swap in my private copy of the row pointers */
        if (p != k) { double *tmp = R[k]; R[k] = R[p]; R[p] = tmp; }

        /* eliminate my rows and look for my candidate of step k+1 */
        const double *pk = R[k];
        bv = -1.0; bi = -1;
        rows_init(&it, t, k + 1, n, &ctr[n + k].v);
        while (rows_next(&it))
            for (int i = it.start; i < it.end; i += it.step) {
                eliminate_row(R[i], pk, k, n + 1);
                double v = fabs(R[i][k + 1]);
                if (better(v, i, bv, bi)) { bv = v; bi = i; }
            }
        cand[(k + 1) & 1][t].val = bv;
        cand[(k + 1) & 1][t].idx = bi;
        pthread_barrier_wait(&bar);              /* end of step k        */
    }
    if (t == 0) t_elim_end = now();

    back_subst_par(t, R);
    free(R);
    return NULL;
}

/* ----------------------------------------------- parallel : basic version */
static double **Rsh;                             /* shared permutation   */

static void *worker_basic(void *arg)
{
    int t = (int)(intptr_t)arg;
    rows_t it;

    for (int k = 0; k < n - 1; k++) {
        /* 1) local pivot search on column k, merged under a mutex */
        double bv = -1.0;
        int    bi = -1;
        rows_init(&it, t, k, n, &ctr[k].v);
        while (rows_next(&it))
            for (int i = it.start; i < it.end; i += it.step) {
                double v = fabs(Rsh[i][k]);
                if (better(v, i, bv, bi)) { bv = v; bi = i; }
            }
        pthread_mutex_lock(&gmax_lock);
        if (better(bv, bi, gmax_val, gmax_idx)) { gmax_val = bv; gmax_idx = bi; }
        pthread_mutex_unlock(&gmax_lock);
        pthread_barrier_wait(&bar);

        /* 2) one thread swaps the rows */
        if (t == 0) {
            int p = gmax_idx;
            if (p != k) { double *tmp = Rsh[k]; Rsh[k] = Rsh[p]; Rsh[p] = tmp; }
            gmax_val = -1.0; gmax_idx = -1;
        }
        pthread_barrier_wait(&bar);

        /* 3) elimination of the rows below the pivot */
        const double *pk = Rsh[k];
        rows_init(&it, t, k + 1, n, &ctr[n + k].v);
        while (rows_next(&it))
            for (int i = it.start; i < it.end; i += it.step)
                eliminate_row(Rsh[i], pk, k, n + 1);
        pthread_barrier_wait(&bar);
    }
    if (t == 0) t_elim_end = now();

    back_subst_par(t, Rsh);
    return NULL;
}

/* ------------------------------------------------------- data & checking */
static uint64_t rng;
static inline double rnd(void)                   /* xorshift64*, [-1,1)  */
{
    rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
    return (double)((rng * 2685821657736338717ULL) >> 11) * 0x1.0p-52 - 1.0;
}

static void init_system(void)
{
    rng = SEED;
    for (int i = 0; i < n; i++) {
        double *ri = Abuf + (size_t)i * ld, s = 0.0;
        for (int j = 0; j < n; j++) { ri[j] = rnd(); s += ri[j]; }
        ri[n] = s;                               /* b = A * ones         */
        R0[i] = ri;
    }
}

/* regenerates A row by row : relative residual and error, no copy of A */
static void check(double *relres, double *maxerr)
{
    double *row = malloc(n * sizeof *row);
    double rmax = 0.0, anorm = 0.0, xnorm = 0.0, emax = 0.0;
    rng = SEED;
    for (int i = 0; i < n; i++) {
        double b = 0.0, ax = 0.0, a1 = 0.0;
        for (int j = 0; j < n; j++) { row[j] = rnd(); b += row[j]; }
        for (int j = 0; j < n; j++) { ax += row[j] * x[j]; a1 += fabs(row[j]); }
        if (fabs(ax - b) > rmax) rmax = fabs(ax - b);
        if (a1 > anorm) anorm = a1;
        if (fabs(x[i]) > xnorm) xnorm = fabs(x[i]);
        if (fabs(x[i] - 1.0) > emax) emax = fabs(x[i] - 1.0);
    }
    free(row);
    *relres = rmax / (anorm * xnorm);
    *maxerr = emax;
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s n threads [block|cyclic|dynamic] [fused|basic] [reps]\n", argv[0]);
        return 1;
    }
    n = atoi(argv[1]);
    P = atoi(argv[2]);
    dist = DIST_CYCLIC;
    if (argc > 3) dist = !strcmp(argv[3], "block") ? DIST_BLOCK
                       : !strcmp(argv[3], "dynamic") ? DIST_DYNAMIC : DIST_CYCLIC;
    sync_mode = (argc > 4 && !strcmp(argv[4], "basic")) ? SYNC_BASIC : SYNC_FUSED;
    int reps = argc > 5 ? atoi(argv[5]) : 3;

    static const char *dname[] = { "block", "cyclic", "dynamic" };
    const char *mode = P == 0 ? "seq" : sync_mode == SYNC_FUSED ? "fused" : "basic";
    const char *dstr = P == 0 ? "-" : dname[dist];

    ld   = (n + 1 + 7) & ~7;                     /* 64-byte aligned rows */
    Abuf = xmalloc_aligned((size_t)n * ld * sizeof(double));
    R0   = malloc(n * sizeof *R0);
    Rsh  = malloc(n * sizeof *Rsh);
    x    = malloc(n * sizeof *x);
    int nctr = 2 * n + n / BS_BLOCK + 2;
    ctr     = xmalloc_aligned(nctr * sizeof(counter_t));
    cand[0] = xmalloc_aligned((P > 0 ? P : 1) * sizeof(cand_t));
    cand[1] = xmalloc_aligned((P > 0 ? P : 1) * sizeof(cand_t));
    pthread_t *th = malloc((P > 0 ? P : 1) * sizeof *th);

    printf("n=%d threads=%d mode=%s dist=%s\n", n, P, mode, dstr);
    double best = 1e30;
    for (int rep = 0; rep < reps; rep++) {
        init_system();
        memset(ctr, 0, nctr * sizeof(counter_t));
        gmax_val = -1.0; gmax_idx = -1;

        double t0 = now();
        if (P == 0) {
            gauss_seq(R0);
        } else {
            memcpy(Rsh, R0, n * sizeof *Rsh);
            pthread_barrier_init(&bar, NULL, P);
            void *(*fn)(void *) = sync_mode == SYNC_FUSED ? worker_fused : worker_basic;
            for (int t = 0; t < P; t++)
                pthread_create(&th[t], NULL, fn, (void *)(intptr_t)t);
            for (int t = 0; t < P; t++)
                pthread_join(th[t], NULL);
            pthread_barrier_destroy(&bar);
        }
        double t1 = now();

        double relres, maxerr;
        check(&relres, &maxerr);
        printf("  rep %d : total %8.4f s  (elim %8.4f s, backsub %7.4f s)  relres %.2e  max|x-1| %.2e\n",
               rep, t1 - t0, t_elim_end - t0, t1 - t_elim_end, relres, maxerr);
        printf("RESULT,%s,%s,%d,%d,%d,%.6f,%.6f,%.6f,%.3e,%.3e\n", mode, dstr, n, P, rep,
               t1 - t0, t_elim_end - t0, t1 - t_elim_end, relres, maxerr);
        if (t1 - t0 < best) best = t1 - t0;
    }
    printf("best total time : %.4f s\n", best);

    xfree_aligned(Abuf); xfree_aligned(ctr);
    xfree_aligned(cand[0]); xfree_aligned(cand[1]);
    free(R0); free(Rsh); free(x); free(th);
    return 0;
}
