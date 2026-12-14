/* Music bank decoder: the C twin of tine.py, bit for bit. Freestanding: no C
 * library but memcpy, memmove, memset and memcmp (declared in room.c); all memory from the caller's arena.
 * FORMAT.md describes the bank. */
#include "tine.h"
#include "room.c"
#include "conv.c"
#include <stddef.h>
#ifdef __clang__
#pragma STDC FP_CONTRACT OFF   /* gcc ignores it: build with -ffp-contract=off, or -std=c11 */
#endif

#define TINE_S 48000
static const double TINE_PI = 3.141592653589793, TINE_2PI = 6.283185307179586, TINE_2OPI = 0.6366197723675814;
static const double TINE_PIO2_HI = 1.5707963267341256, TINE_PIO2_LO = 6.077100506506192e-11;
static const double TINE_LN10_20 = 0.11512925464970229, TINE_LN2_1200 = 0.0005776226504666211, TINE_LN2_12 = 0.057762265046662105;
static const double TINE_SQRT2 = 1.4142135623730951;

enum { P_HDR, P_F64, P_ROOM, P_ATT, P_K, P_J, P_DECAY, P_DFREQ, P_MDB, P_MPH, P_BIN, P_LDB, P_LPH, P_NB, P_NE,
       P_EV, P_KEY, P_RATE, P_POS0, P_PCDT, P_PCC, P_TONE, P_GN, P_GDT, P_GDB, P_SYN, P_COUNT };

typedef struct { const uint8_t *p; uint32_t n, i; int w; } plane;
typedef struct {
    plane pl[P_COUNT]; int bad;
    uint8_t *mem; size_t cap, used;
} tine_ctx;




/* ---- the arena ---- */
#ifdef TINE_PEAK
static size_t tine_peak;                  /* the most of the arena used, for measuring */
#endif
static void *tine_alloc(tine_ctx *c, size_t n)
{
    n = (n + 15) & ~(size_t)15;
    if (c->bad || n > c->cap - c->used) { if (!c->bad) c->bad = TINE_EMEM; return 0; }
    void *p = c->mem + c->used; c->used += n;
#ifdef TINE_PEAK
    if (c->used > tine_peak) tine_peak = c->used;
#endif
    return p;
}
static double *tine_zeros(tine_ctx *c, size_t n)
{
    double *p = (double *)tine_alloc(c, n * sizeof(double));
    if (p) for (size_t i = 0; i < n; i++) p[i] = 0.0;
    return p;
}

/* ---- planes ---- */
static int64_t get(tine_ctx *c, int k)
{
    plane *p = &c->pl[k];
    if (c->bad || p->i >= p->n) { if (!c->bad) c->bad = TINE_EBANK; return 0; }
    const uint8_t *q = p->p + (size_t)p->i * p->w; p->i++;
    uint64_t v = 0;
    for (int b = 0; b < p->w; b++) v |= (uint64_t)q[b] << (8 * b);
    if (p->w < 8 && (v >> (8 * p->w - 1)) & 1) v |= ~(uint64_t)0 << (8 * p->w);
    return (int64_t)v;
}
static void skip(tine_ctx *c, int k, int64_t n)
{
    plane *p = &c->pl[k];
    if (c->bad) return;
    if (n < 0 || (uint64_t)n > p->n - p->i) { c->bad = TINE_EBANK; return; }
    p->i += (uint32_t)n;
}
static double getf64(tine_ctx *c) { int64_t v = get(c, P_F64); double d; memcpy(&d, &v, 8); return d; }
static double getf32(tine_ctx *c, int k) { int32_t v = (int32_t)get(c, k); float f; memcpy(&f, &v, 4); return (double)f; }
static int fin(double x) { return x == x && x - x == 0.0; }
#ifdef TINE_DEBUG
static int tine_line;
#define BAD(cond) do { if (cond) { if (!c->bad) { c->bad = TINE_EBANK; tine_line = __LINE__; } return 0; } } while (0)
#else
#define BAD(cond) do { if (cond) { if (!c->bad) c->bad = TINE_EBANK; return 0; } } while (0)
#endif

/* ---- arithmetic ---- */
static double dfloor(double x)
{
    if (!(x > -4503599627370496.0 && x < 4503599627370496.0)) return x;
    double t = (double)(int64_t)x;
    return t > x ? t - 1.0 : t;
}
static void dsincos(double th, double *s, double *co)
{
    if (!(th > -1e15 && th < 1e15)) th = 0.0;
    double k = dfloor(th * TINE_2OPI + 0.5);
    double r = (th - k * TINE_PIO2_HI) - k * TINE_PIO2_LO;
    int q = (int)((int64_t)k & 3);
    double s0 = ssin(r), c0 = scos(r);
    *s = q == 0 ? s0 : q == 1 ? c0 : q == 2 ? -s0 : -c0;
    *co = q == 0 ? c0 : q == 1 ? -s0 : q == 2 ? -c0 : s0;
}
static double dsin(double x) { double s, c; dsincos(x, &s, &c); return s; }
static double dcos(double x) { double s, c; dsincos(x, &s, &c); return c; }
static double dpow(double a, double b) { return dexp(b * dlog(a)); }

/* piecewise linear through (xp, fp), held flat outside */
static double lin(double t, const double *xp, const double *fp, int n, int *j)
{
    if (n == 1) return fp[0];
    if (t <= xp[0]) return fp[0];
    if (t >= xp[n - 1]) return fp[n - 1];
    while (*j < n - 2 && t >= xp[*j + 1]) (*j)++;
    double x0 = xp[*j], x1 = xp[*j + 1], f0 = fp[*j], f1 = fp[*j + 1];
    return f0 + (t - x0) * ((f1 - f0) / (x1 - x0));
}

/* exp(scale * the line through (xp, fp)) at i = 0, 1, 2, ... in turn, held flat
 * outside (expcurve in tine.py): each piece between two points is one real
 * phasor from its first sample, in blocks of 64; xp holds increasing integers */
typedef struct { const double *xp, *fp; int n, k; double scale, c, R[64], P, B; int64_t idx; } curve;
static void curve_init(curve *q, const double *xp, const double *fp, int n, double scale)
{
    q->xp = xp; q->fp = fp; q->n = n; q->k = -2; q->scale = scale;
}
static double curve_at(curve *q, int64_t i)
{
    int k = q->k < -1 ? -1 : q->k;
    while (k < q->n - 1 && (double)i >= q->xp[k + 1]) k++;
    if (k != q->k) {
        q->k = k;
        if (k < 0) q->c = dexp(q->scale * q->fp[0]);
        else if (k == q->n - 1) q->c = dexp(q->scale * q->fp[q->n - 1]);
        else {
            double slope = (q->fp[k + 1] - q->fp[k]) / (q->xp[k + 1] - q->xp[k]);
            double p = dexp(q->scale * slope);
            q->B = dexp(q->scale * (q->fp[k] + ((double)i - q->xp[k]) * slope));
            q->R[0] = 1.0;
            for (int j = 1; j < 64; j++) q->R[j] = q->R[j - 1] * p;
            q->P = q->R[63] * p; q->idx = 0;
        }
    }
    if (k < 0 || k == q->n - 1) return q->c;
    int j = (int)(q->idx & 63);
    if (j == 0 && q->idx) q->B = q->B * q->P;
    q->idx++;
    return q->B * q->R[j];
}

/* ---- FFT of a power of two (twiddles by octant, as conv.c) ---- */
static void fft_tw(double *wc, double *ws, int n)
{
    const double step = 6.283185307179586476925286766559 / n;
    for (int k = 0; k < n / 2; k++) {
        int j = k <= n / 4 ? k : n / 2 - k; double cc, ss;
        if (j <= n / 8) { cc = scos(j * step); ss = ssin(j * step); }
        else { int m = n / 4 - j; cc = ssin(m * step); ss = scos(m * step); }
        wc[k] = k <= n / 4 ? cc : -cc; ws[k] = ss;
    }
}
static void fft_n(double *re, double *im, int n, const double *wc, const double *ws, int inverse)
{
    for (int i = 0, j = 0; i < n; i++) {             /* bit reversal */
        if (j > i) { double t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
        int m = n >> 1;
        while (m && (j & m)) { j ^= m; m >>= 1; }
        j |= m;
    }
    for (int size = 2; size <= n; size *= 2) {
        int h = size / 2, step = n / size;
        for (int s = 0; s < n; s += size)
            for (int j = 0; j < h; j++) {
                double wr = wc[j * step], wi = inverse ? ws[j * step] : -ws[j * step];
                double br = re[s + j + h], bi = im[s + j + h];
                double tr = wr * br - wi * bi, ti = wr * bi + wi * br;
                double ar = re[s + j], ai = im[s + j];
                re[s + j] = ar + tr; im[s + j] = ai + ti;
                re[s + j + h] = ar - tr; im[s + j + h] = ai - ti;
            }
    }
}
/* Bluestein for one length: twiddles, chirp and the chirp's transform, kept */
typedef struct { int n, M; double *wc, *ws, *qs, *qc, *br, *bi, *ar, *ai; } blue;
static int blue_init(tine_ctx *c, blue *B, int n)
{
    int M = 1; while (M < 2 * n - 1) M *= 2;
    B->n = n; B->M = M;
    B->wc = tine_alloc(c, sizeof(double) * (size_t)M / 2); B->ws = tine_alloc(c, sizeof(double) * (size_t)M / 2);
    B->br = tine_zeros(c, (size_t)M); B->bi = tine_zeros(c, (size_t)M); B->ar = tine_alloc(c, sizeof(double) * (size_t)M); B->ai = tine_alloc(c, sizeof(double) * (size_t)M);
    B->qs = tine_alloc(c, sizeof(double) * (size_t)n); B->qc = tine_alloc(c, sizeof(double) * (size_t)n);
    if (c->bad) return 0;
    fft_tw(B->wc, B->ws, M);
    for (int m = 0; m < n; m++) {
        uint64_t r = ((uint64_t)m * (uint64_t)m) % (2 * (uint64_t)n);
        dsincos((double)r * (TINE_PI / n), &B->qs[m], &B->qc[m]);
        B->br[m] = B->qc[m]; B->bi[m] = -B->qs[m];
        if (m) { B->br[M - m] = B->qc[m]; B->bi[M - m] = -B->qs[m]; }
    }
    fft_n(B->br, B->bi, M, B->wc, B->ws, 0);
    return 1;
}
/* or + i oi = sum_k z_k e^{+2 pi i k t / n}, t < n */
static void idft(blue *B, const double *zr, const double *zi, double *or_, double *oi)
{
    int n = B->n, M = B->M; double *ar = B->ar, *ai = B->ai;
    for (int m = 0; m < M; m++) { ar[m] = 0.0; ai[m] = 0.0; }
    for (int m = 0; m < n; m++) { ar[m] = zr[m] * B->qc[m] - zi[m] * B->qs[m]; ai[m] = zr[m] * B->qs[m] + zi[m] * B->qc[m]; }
    fft_n(ar, ai, M, B->wc, B->ws, 0);
    for (int k = 0; k < M; k++) {
        double Cr = ar[k] * B->br[k] - ai[k] * B->bi[k], Ci = ar[k] * B->bi[k] + ai[k] * B->br[k];
        ar[k] = Cr; ai[k] = Ci;
    }
    fft_n(ar, ai, M, B->wc, B->ws, 1);
    double sc = 1.0 / M;
    for (int k = 0; k < n; k++) { double cr = ar[k] * sc, ci = ai[k] * sc; or_[k] = B->qc[k] * cr - B->qs[k] * ci; oi[k] = B->qc[k] * ci + B->qs[k] * cr; }
}

/* ---- IIR: one biquad, transposed direct form II, double ---- */
static void biquad(double *x, int n, const double *k, int reverse)
{
    double z0 = 0, z1 = 0;
    for (int ii = 0; ii < n; ii++) {
        int i = reverse ? n - 1 - ii : ii;
        double v = x[i], y = k[0] * v + z0;
        z0 = k[1] * v - k[3] * y + z1;
        z1 = k[2] * v - k[4] * y;
        x[i] = y;
    }
}
static void butter2(double fc, int high, double *k)
{
    double K = dsin(TINE_PI * fc / TINE_S) / dcos(TINE_PI * fc / TINE_S);
    double norm = 1.0 / (1.0 + TINE_SQRT2 * K + K * K);
    double a1 = 2.0 * (K * K - 1.0) * norm, a2 = (1.0 - TINE_SQRT2 * K + K * K) * norm;
    if (high) { k[0] = norm; k[1] = -2.0 * norm; k[2] = norm; }
    else { double b0 = K * K * norm; k[0] = b0; k[1] = 2.0 * b0; k[2] = b0; }
    k[3] = a1; k[4] = a2;
}

/* ---- templates ---- */
typedef struct { float *x; int n, rate, a, b, kind; } tpl;     /* x: the note, kept in float */

static int modal(tine_ctx *c, tpl *t, int synth)
{
    int n = t->n, rate = t->rate;
    double f0 = getf64(c), B = getf64(c), q = getf64(c), dbs = getf64(c);
    int64_t phb = get(c, P_HDR), s = get(c, P_HDR), cf = get(c, P_HDR), npart = get(c, P_HDR);
    BAD(!(s >= 0 && cf > 0 && s + cf <= n && phb >= 0 && phb <= 16 && npart >= 0 && npart <= 100000));
    BAD(!(fin(f0) && fin(B) && fin(q) && fin(dbs)));
    if (!synth) {
        skip(c, P_ATT, s + cf);
        int64_t k = 0;
        for (int64_t p = 0; p < npart; p++) {
            k += get(c, P_K); int64_t J = get(c, P_J);
            BAD(c->bad || !(k > 0 && k < 100000 && J > 0 && J <= 16));
            skip(c, P_DECAY, J); skip(c, P_DFREQ, J); skip(c, P_MDB, J); skip(c, P_MPH, J);
        }
        return !c->bad;
    }
    float *xf = tine_alloc(c, sizeof(float) * (size_t)n);
    size_t m0 = c->used;
    double *y = tine_zeros(c, (size_t)n), *xa = tine_alloc(c, sizeof(double) * (size_t)(s + cf));
    if (c->bad) return 0;
    int64_t acc = 0;
    for (int64_t i = 0; i < s + cf; i++) { acc += get(c, P_ATT); xa[i] = (double)acc * q; }
    int L = (int)(n - s), nb = (L + 63) / 64;
    int64_t k = 0;
    size_t mark = c->used;
    double *br = tine_alloc(c, sizeof(double) * (size_t)nb), *bi = tine_alloc(c, sizeof(double) * (size_t)nb);
    if (c->bad) return 0;
    for (int64_t p = 0; p < npart; p++) {
        k += get(c, P_K); int64_t J = get(c, P_J);
        BAD(c->bad || !(k > 0 && k < 100000 && J > 0 && J <= 16));
        double fk = (double)k * f0 * dsqrt(1.0 + B * (double)k * (double)k);
        for (int64_t j = 0; j < J; j++) {
            double qd = (double)get(c, P_DECAY), qf = (double)get(c, P_DFREQ), mdb = (double)get(c, P_MDB), mph = (double)get(c, P_MPH);
            if (c->bad) return 0;
            double d = dexp(qd * 0.01) / rate;
            double w = TINE_2PI * (fk + qf * 0.01) / rate;
            double mag = dexp(mdb * (dbs * TINE_LN10_20)), sp, cp;
            dsincos(mph * (TINE_2PI / (double)(1 << phb)), &sp, &cp);
            double wsv = w * (double)s; wsv = wsv - TINE_2PI * dfloor(wsv / TINE_2PI);
            double ss, cs; dsincos(wsv, &ss, &cs);
            double Ar = mag * cp, Ai = mag * sp;
            double Ar2 = Ar * cs - Ai * ss, Ai2 = Ar * ss + Ai * cs;
            double e = dexp(-d), sw, cw; dsincos(w, &sw, &cw);
            double pr = e * cw, pi = e * sw;
            double Rr[64], Ri[64]; Rr[0] = 1.0; Ri[0] = 0.0;
            for (int m = 1; m < 64; m++) { Rr[m] = Rr[m - 1] * pr - Ri[m - 1] * pi; Ri[m] = Rr[m - 1] * pi + Ri[m - 1] * pr; }
            double Pr = Rr[63] * pr - Ri[63] * pi, Pi = Rr[63] * pi + Ri[63] * pr;
            br[0] = Ar2; bi[0] = Ai2;
            for (int b = 1; b < nb; b++) { br[b] = br[b - 1] * Pr - bi[b - 1] * Pi; bi[b] = br[b - 1] * Pi + bi[b - 1] * Pr; }
            double *ys = y + s;
            for (int i = 0; i < L; i++) { int b = i >> 6, m = i & 63; ys[i] = ys[i] + (br[b] * Rr[m] - bi[b] * Ri[m]); }
        }
    }
    c->used = mark;
    for (int i = 0; i < n; i++) {
        double w = ((double)i - (double)s) / (double)cf; w = w < 0.0 ? 0.0 : w > 1.0 ? 1.0 : w;
        double xp = i < s + cf ? xa[i] : 0.0;
        xf[i] = (float)(xp * (1.0 - w) + y[i] * w);
    }
    c->used = m0;
    t->x = xf;
    return 1;
}

/* lines and noise over N samples, periodic in N */
static int segment(tine_ctx *c, int N, int rate, const int64_t *bands, int nbands, double dbs, int phb, uint64_t seed, int env, double *out)
{
    int H = N / 2 + 1;
    int64_t nl = get(c, P_HDR);
    BAD(c->bad || !(nl >= 0 && nl <= H));
    if (!out) {                                   /* parse only */
        int64_t bin = 0, last = -1;
        for (int64_t i = 0; i < nl; i++) { bin += get(c, P_BIN); BAD(c->bad || bin <= last || bin > N / 2); last = bin; }
        skip(c, P_LDB, nl); skip(c, P_LPH, nl); skip(c, P_NB, nbands - 1);
        if (env) {
            int64_t hop = get(c, P_HDR), nf = get(c, P_HDR);
            BAD(c->bad || !(hop > 0 && nf > 0 && nf <= N / hop + 2));
            skip(c, P_NE, nf);
        }
        return !c->bad;
    }
    size_t mark = c->used;
    double *hr = tine_zeros(c, (size_t)H), *hi = tine_zeros(c, (size_t)H), *nr = tine_zeros(c, (size_t)H), *ni = tine_zeros(c, (size_t)H);
    uint8_t *taken = tine_alloc(c, (size_t)H);
    double *zr = tine_alloc(c, sizeof(double) * (size_t)N), *zi = tine_alloc(c, sizeof(double) * (size_t)N), *noise = tine_alloc(c, sizeof(double) * (size_t)N);
    if (c->bad) return 0;
    memset(taken, 0, (size_t)H);
    int64_t bin = 0, last = -1;
    /* the planes hold all bins, then all levels, then all phases */
    plane pb = c->pl[P_BIN];
    for (int64_t i = 0; i < nl; i++) { bin += get(c, P_BIN); BAD(c->bad || bin <= last || bin > N / 2); last = bin; taken[bin] = 1; }
    c->pl[P_BIN] = pb; bin = 0;
    for (int64_t i = 0; i < nl; i++) {
        bin += get(c, P_BIN);
        double mag = dexp((double)get(c, P_LDB) * (dbs * TINE_LN10_20)), ps, pc;
        dsincos((double)get(c, P_LPH) * (TINE_2PI / (double)(1 << phb)), &ps, &pc);
        hr[bin] = mag * pc; hi[bin] = mag * ps;
    }
    if (c->bad) return 0;
    taken[0] = 1;
    /* noise: a level per band, phases from the segment's generator */
    pcg64 g = {{0, seed}, {0, 0xda3e39cb94b95bdbull}};
    int64_t qb = 0;
    for (int bnd = 0; bnd < nbands - 1; bnd++) {
        qb += get(c, P_NB);
        int64_t lo = (bands[bnd] * N + rate - 1) / rate, hi_ = (bands[bnd + 1] * N + rate - 1) / rate;
        if (lo > H) lo = H;
        if (hi_ > H) hi_ = H;
        double amp = dexp((double)qb * TINE_LN10_20);
        for (int64_t k = lo; k < hi_; k++) if (!taken[k]) nr[k] = amp;
    }
    if (c->bad) return 0;
    for (int k = 0; k < H; k++) {
        double u = (double)(pcg_next(&g) >> 11) * (1.0 / 9007199254740992.0), us, uc;
        dsincos(u * TINE_2PI, &us, &uc);
        double a = nr[k]; nr[k] = a * uc; ni[k] = a * us;
    }
    /* both spectra hermitian, then one inverse transform: lines + i noise */
    blue B;
    if (!blue_init(c, &B, N)) return 0;
    int top = (N - 1) / 2;
    for (int k = 0; k < N; k++) {
        double a = 0, b = 0, g = 0, h = 0;              /* lines a + ib, noise g + ih, as hermitian() */
        if (k < H) { a = hr[k]; b = hi[k]; g = nr[k]; h = ni[k]; }
        if (k == 0 || (N % 2 == 0 && k == N / 2)) { b = 0.0; h = 0.0; }
        if (k >= N - top && k > 0) { a = hr[N - k]; b = -hi[N - k]; g = nr[N - k]; h = -ni[N - k]; }
        zr[k] = a - h; zi[k] = b + g;
    }
    idft(&B, zr, zi, out, noise);
    if (env) {
        int64_t hop = get(c, P_HDR), nf = get(c, P_HDR);
        BAD(c->bad || !(hop > 0 && nf > 0 && nf <= N / hop + 2));
        double *xp = tine_alloc(c, sizeof(double) * (size_t)nf), *ge = tine_alloc(c, sizeof(double) * (size_t)nf);
        if (c->bad) return 0;
        int64_t qe = 0;
        for (int64_t i = 0; i < nf; i++) { qe += get(c, P_NE); xp[i] = (double)(i * hop + hop / 2); ge[i] = dexp((double)qe * TINE_LN10_20); }
        if (c->bad) return 0;
        int j = 0;
        for (int i = 0; i < N; i++) noise[i] = noise[i] * lin((double)i, xp, ge, (int)nf, &j);
    }
    for (int i = 0; i < N; i++) out[i] = out[i] + noise[i];
    c->used = mark;
    return 1;
}

static int looped(tine_ctx *c, tpl *t, const int64_t *bands, int nbands, uint64_t seed, int synth)
{
    int64_t a = get(c, P_HDR), b = get(c, P_HDR), cf = get(c, P_HDR); double dbs = getf64(c); int64_t phb = get(c, P_HDR);
    BAD(c->bad || !(cf > 0 && a >= 0 && a + cf <= t->n && a < b && b - a >= cf && b - a <= 4 * TINE_S * 4 && phb >= 0 && phb <= 16 && fin(dbs)));
    int n = t->n, L = (int)(b - a);
    t->a = (int)a; t->b = (int)b;
    if (!synth) {
        if (!segment(c, (int)(a + cf), t->rate, bands, nbands, dbs, (int)phb, seed, 1, 0)) return 0;
        return segment(c, L, t->rate, bands, nbands, dbs, (int)phb, seed + 1, 0, 0);
    }
    float *xf = tine_alloc(c, sizeof(float) * (size_t)n);
    size_t mark = c->used;
    double *y = tine_alloc(c, sizeof(double) * (size_t)n);
    double *head = tine_alloc(c, sizeof(double) * (size_t)(a + cf)), *loop = tine_alloc(c, sizeof(double) * (size_t)L);
    if (c->bad) return 0;
    if (!segment(c, (int)(a + cf), t->rate, bands, nbands, dbs, (int)phb, seed, 1, head)) return 0;
    if (!segment(c, L, t->rate, bands, nbands, dbs, (int)phb, seed + 1, 0, loop)) return 0;
    for (int i = 0; i < n; i++) { int64_t m = ((int64_t)i - a) % L; if (m < 0) m += L; y[i] = loop[m]; }
    for (int i = 0; i < a + cf; i++) {
        double w = 1.0;
        if (i >= a) w = 0.5 + 0.5 * dcos(TINE_PI * (double)(i - a) / (double)cf);
        y[i] = head[i] + y[i] * (1.0 - w);
    }
    for (int i = 0; i < n; i++) xf[i] = (float)y[i];
    c->used = mark;
    t->x = xf; t->a = (int)a; t->b = (int)b;
    return 1;
}

/* ---- the additive patches ---- */
typedef struct { double ratio, amp, ph0, dec; int pm; } partial;
typedef struct {
    double gain, tilt, extra, tau, decay, release, pm_depth, pm_rate, vref, vexp, part;
    int apow, fade, ntaps, npart; double taps[8]; partial pt[16];
} patch;

static int read_patch(tine_ctx *c, patch *p)
{
    double *f = &p->gain;
    for (int i = 0; i < 11; i++) f[i] = getf64(c);
    p->apow = (int)get(c, P_HDR); p->fade = (int)get(c, P_HDR); int64_t nt = get(c, P_HDR);
    BAD(c->bad || !(nt > 0 && nt <= 8));
    p->ntaps = (int)nt;
    for (int i = 0; i < nt; i++) p->taps[i] = getf64(c);
    int64_t np = get(c, P_HDR);
    BAD(c->bad || !(np >= 0 && np <= 16));
    p->npart = (int)np;
    for (int i = 0; i < np; i++) {
        p->pt[i].ratio = getf64(c); p->pt[i].amp = getf64(c); p->pt[i].ph0 = getf64(c); p->pt[i].dec = getf64(c);
        p->pt[i].pm = (int)get(c, P_HDR);
    }
    return !c->bad;
}

/* z_i = A p^i, i < n, in blocks of 64 (zr or zi may be 0) */
static void phasor(double Ar, double Ai, double pr, double pi, int n, double *zr, double *zi)
{
    double Rr[64], Ri[64]; Rr[0] = 1.0; Ri[0] = 0.0;
    for (int j = 1; j < 64; j++) { Rr[j] = Rr[j - 1] * pr - Ri[j - 1] * pi; Ri[j] = Rr[j - 1] * pi + Ri[j - 1] * pr; }
    double Pr = Rr[63] * pr - Ri[63] * pi, Pi = Rr[63] * pi + Ri[63] * pr, Br = Ar, Bi = Ai;
    for (int i = 0; i < n; i += 64) {
        if (i) { double t = Br * Pr - Bi * Pi; Bi = Br * Pi + Bi * Pr; Br = t; }
        for (int j = 0; j < 64 && i + j < n; j++) {
            if (zr) zr[i + j] = Br * Rr[j] - Bi * Ri[j];
            if (zi) zi[i + j] = Br * Ri[j] + Bi * Rr[j];
        }
    }
}
static int release_start(double dur, int length)
{
    double d = dur * 48000.0; int64_t i0 = d < 4e15 ? (int64_t)dfloor(d) : length;
    while (i0 > 0 && (double)(i0 - 1) / 48000.0 - dur > 0.0) i0--;
    while (i0 < length && !((double)i0 / 48000.0 - dur > 0.0)) i0++;
    return (int)(i0 < length ? i0 : length);
}
/* the note before its tap and velocity gains: x[length], scratch 4 * length */
static void note(const patch *p, int n, double dur, int length, double *x, double *w)
{
    double *zr = w, *zi = w + length, *sa = w + 2 * (size_t)length, *ca = w + 3 * (size_t)length;
    double f = 440.0 * dexp((double)(n - 69) * TINE_LN2_12);
    int pm_on = p->pm_depth != 0.0;
    if (pm_on) {
        double wa = TINE_2PI * p->pm_rate / 48000.0, f2 = f - TINE_2PI * dfloor(f / TINE_2PI);
        phasor(dcos(f2), dsin(f2), dcos(wa), dsin(wa), length, 0, zi);
        for (int i = 0; i < length; i++) dsincos(zi[i] * p->pm_depth, &sa[i], &ca[i]);
    }
    for (int i = 0; i < length; i++) x[i] = 0.0;
    for (int k = 0; k < p->npart; k++) {
        const partial *q = &p->pt[k];
        double wk = TINE_2PI * (q->ratio * f) / 48000.0, e = dexp(-q->dec / 48000.0);
        phasor(q->amp * dcos(q->ph0), q->amp * dsin(q->ph0), e * dcos(wk), e * dsin(wk), length, zr, zi);
        if (q->pm == 0 || !pm_on) for (int i = 0; i < length; i++) x[i] = x[i] + zi[i];
        else for (int i = 0; i < length; i++) x[i] = x[i] + (zi[i] * ca[i] + (double)q->pm * (zr[i] * sa[i]));
    }
    phasor(1.0, 0.0, dexp(-1.0 / (p->tau * 48000.0)), 0.0, length, zr, 0);
    phasor(1.0, 0.0, dexp(-p->decay / 48000.0), 0.0, length, zi, 0);
    for (int i = 0; i < length; i++) { double a = 1.0 - zr[i]; if (p->apow == 2) a = a * a; ca[i] = a * zi[i]; }
    int i0 = release_start(dur, length);
    if (i0 < length) {
        phasor(dexp(-p->release * ((double)i0 / 48000.0 - dur)), 0.0, dexp(-p->release / 48000.0), 0.0, length - i0, zr, 0);
        for (int i = i0; i < length; i++) ca[i] = ca[i] * zr[i - i0];
    }
    double g = p->gain * dpow(440.0 / f, p->tilt);
    int m = p->fade < length ? p->fade : length;
    for (int i = 0; i < length; i++) {
        double y = x[i] * ca[i] * g;
        if (m > 1 && i >= length - m) y = y * (1.0 - (double)(i - (length - m)) / (double)(m - 1));
        x[i] = y;
    }
}

/* ---- events ---- */
static double cubic(const tpl *t, double pos)
{
    if (!(pos >= -8.0)) pos = -8.0;          /* and NaN */
    if (pos > t->n + 8.0) pos = t->n + 8.0;
    double fl = dfloor(pos), f = pos - fl; int64_t i = (int64_t)fl;
    if (i < -1 || i > t->n) return 0.0;
    double p[4];
    for (int k = 0; k < 4; k++) { int64_t j = i + k - 1; p[k] = (j >= 0 && j < t->n) ? (double)t->x[j] : 0.0; }
    return p[1] + 0.5 * f * (p[2] - p[0] + f * (2.0 * p[0] - 5.0 * p[1] + 4.0 * p[2] - p[3] + f * (3.0 * (p[1] - p[2]) + p[3] - p[0])));
}

static int64_t sampled(tine_ctx *c, const tpl *tpls, int nt, double *dst, int64_t frame, int64_t Lp, int render, uint8_t *used)
{
    int64_t key = get(c, P_KEY), length = get(c, P_HDR), pk = get(c, P_HDR);
    BAD(c->bad || !(key >= 0 && key < nt && length > 0 && length <= 60 * TINE_S && pk >= 0 && pk <= length));
    if (used) used[key] = 1;
    const tpl *t = &tpls[key];
    double r0 = getf32(c, P_RATE), p0 = (double)get(c, P_POS0) / 256.0;
    BAD(c->bad || !(fin(r0) && fin(p0)));
    size_t mark = c->used;
    double *x = render ? tine_alloc(c, sizeof(double) * (size_t)length) : 0;
    double *qt = 0, *qc = 0;
    if (pk) {
        BAD(pk < 2);
        qt = tine_alloc(c, sizeof(double) * (size_t)pk); qc = tine_alloc(c, sizeof(double) * (size_t)pk);
        if (c->bad) return 0;
        int64_t at = 0, ac = 0;
        for (int64_t i = 0; i < pk; i++) { at += get(c, P_PCDT); ac += get(c, P_PCC); qt[i] = (double)(at * 96); qc[i] = (double)ac * 0.25; BAD(c->bad || (i && !(qt[i] > qt[i - 1]))); }
    }
    int64_t tone = get(c, P_TONE); double fc = 0, kk = 0;
    if (tone) { fc = (double)get(c, P_TONE) * 8.0; kk = (double)get(c, P_TONE) * 0.01; BAD(c->bad || !(fc > 0 && fc < TINE_S / 2)); }
    int64_t gn = get(c, P_GN);
    BAD(c->bad || !(gn >= 2 && gn <= 1000000));
    double *gt = tine_alloc(c, sizeof(double) * (size_t)gn), *gd = tine_alloc(c, sizeof(double) * (size_t)gn);
    if (c->bad) return 0;
    int64_t at = 0, ad = 0;
    for (int64_t i = 0; i < gn; i++) { at += get(c, P_GDT); ad += get(c, P_GDB); gt[i] = (double)(at * 240); gd[i] = (double)ad * 0.1; BAD(c->bad || (i && !(gt[i] > gt[i - 1]))); }
    if (!render) { c->used = mark; return length; }
    double acc = 0.0; curve qp, qg;
    if (pk) curve_init(&qp, qt, qc, (int)pk, TINE_LN2_1200);
    curve_init(&qg, gt, gd, (int)gn, TINE_LN10_20);
    double fa = (double)t->a, fb = (double)t->b, Lf = (double)(t->b - t->a);
    for (int64_t i = 0; i < length; i++) {
        if (i && pk) acc = acc + r0 * curve_at(&qp, i - 1);
        double p = pk ? (i ? p0 + acc : p0) : p0 + (double)i * r0;
        if (t->b > t->a && p >= fb) {
            double d = p - fb, kq = dfloor(d / Lf), m = d - kq * Lf;
            if (m < 0.0) m = m + Lf; else if (m >= Lf) m = m - Lf;
            p = fa + m;
        }
        x[i] = cubic(t, p);
    }
    if (tone) {
        double k[5]; butter2(fc, 0, k);
        double *lo = tine_alloc(c, sizeof(double) * (size_t)length);
        if (c->bad) return 0;
        for (int64_t i = 0; i < length; i++) lo[i] = x[i];
        biquad(lo, (int)length, k, 0); biquad(lo, (int)length, k, 1);
        for (int64_t i = 0; i < length; i++) x[i] = lo[i] + (x[i] - lo[i]) * kk;
    }
    for (int64_t i = 0; i < length; i++) {
        double y = x[i] * curve_at(&qg, i);
        int64_t o = frame + i;
        if (o >= 0 && o < Lp) dst[o] = dst[o] + y;
    }
    c->used = mark;
    return length;
}

/* ---- pieces, a step at a time ---- */
typedef struct {
    tine_ctx c;
    int stage, which;
    int64_t nt, nb, npt;
    int64_t *bands; tpl *tpls; plane (*snap)[P_COUNT]; uint8_t *used; patch *pats;
    uint8_t *rec; int64_t rl; double *H; int hn;
    plane at[P_COUNT];                      /* the planes where the piece starts */
    int64_t ti;                             /* the next template to make */
    int64_t frames, L, loop, roll, fi, fo, nev, e, frame, i;
    double rg, G, hp;
    double *ds, *da, *blk; size_t mark;
    int64_t cpi, cn, cdq, clen, ccap; double *cache;   /* the last note, for the next tap */
    int16_t *out; int64_t cap;
} tine_job;
enum { ST_ROOM, ST_TPL, ST_HEAD, ST_EV, ST_DRY, ST_WET, ST_OUT, ST_DONE };

static int piece_head(tine_ctx *c, tine_job *j)
{
    j->frames = get(c, P_HDR); j->L = get(c, P_HDR); j->loop = get(c, P_HDR); j->roll = get(c, P_HDR);
    j->fi = get(c, P_HDR); j->fo = get(c, P_HDR); j->nev = get(c, P_HDR);
    j->rg = getf64(c); j->G = getf64(c); j->hp = getf64(c);
    BAD(c->bad || !(j->frames > 0 && j->frames <= j->L && j->L <= (int64_t)3600 * TINE_S && j->roll >= 0 && j->roll < j->frames
                    && j->fi >= 0 && j->fo >= 0 && j->fi + j->fo <= j->frames && j->nev >= 0));
    BAD(!(fin(j->rg) && fin(j->G) && j->hp > 0 && j->hp < TINE_S / 2));
    j->e = 0; j->frame = 0;
    return 1;
}

/* one event of the piece: its cost in samples, or 0 */
static int64_t piece_event(tine_ctx *c, tine_job *j, int render, uint8_t *used)
{
    j->frame += get(c, P_EV); int64_t kind = get(c, P_EV), frame = j->frame, L = j->L;
    BAD(c->bad || frame < -(int64_t)3600 * TINE_S || frame > L);
    if (kind == 0) {
        int64_t n = sampled(c, j->tpls, (int)j->nt, j->ds, frame, L, render, used);
        return n > 0 ? 4 * n : 0;
    }
    BAD(kind != 1);
    int64_t pi = get(c, P_SYN), n = get(c, P_SYN), v = get(c, P_SYN), tap = get(c, P_SYN), dq = get(c, P_SYN), length = get(c, P_SYN);
    BAD(c->bad || !(pi >= 0 && pi < j->npt && n >= 0 && n <= 127 && v >= 1 && v <= 127 && tap >= 0 && tap < j->pats[pi].ntaps && length > 0 && length <= 60 * TINE_S && dq >= 0));
    if (!render) return 1;
    int64_t cost = length;
    if (!(j->cache && j->cpi == pi && j->cn == n && j->cdq == dq && j->clen == length)) {
        size_t m2 = c->used;
        double *xn = tine_alloc(c, sizeof(double) * (size_t)length), *sc = tine_alloc(c, sizeof(double) * 4 * (size_t)length);
        if (c->bad) return 0;
        note(&j->pats[pi], (int)n, (double)dq / (16.0 * TINE_S), (int)length, xn, sc);
        cost += length * (4 + j->pats[pi].npart);
        if (!j->cache || length > j->ccap) { c->used = m2; j->cache = 0; }
        if (!j->cache) {                        /* keep it for the next tap: move it down */
            c->used = m2; j->cache = tine_alloc(c, sizeof(double) * (size_t)length);
            if (c->bad) return 0;
            memmove(j->cache, xn, sizeof(double) * (size_t)length); j->ccap = length;
        } else { memcpy(j->cache, xn, sizeof(double) * (size_t)length); c->used = m2; }
        j->cpi = pi; j->cn = n; j->cdq = dq; j->clen = length;
    }
    const patch *q = &j->pats[pi];
    double gv = q->taps[tap] * dpow((double)v / q->vref, q->vexp) * q->part;
    for (int64_t i = 0; i < length; i++) { int64_t o = frame + i; if (o >= 0 && o < L) j->da[o] = j->da[o] + j->cache[i] * gv; }
    return cost;
}

/* one item of work: its cost, 0 when the stage moved on, or -1 on an error (in c->bad) */
static int64_t job_item(tine_job *j)
{
    tine_ctx *c = &j->c;
    switch (j->stage) {
    case ST_ROOM: {
        int64_t *hq = tine_alloc(c, sizeof(int64_t) * ROOM_MAX);
        if (c->bad) return -1;
        int hn = room_build(j->rec, (int)j->rl, hq, ROOM_MAX);
        if (hn <= 0 || hn > CV_PMAX * CV_B) { c->bad = TINE_EBANK; return -1; }
        j->H = tine_alloc(c, sizeof(double) * (size_t)hn);
        if (c->bad) return -1;
        for (int i = 0; i < hn; i++) j->H[i] = (double)hq[i] * (1.0 / 1073741824.0);
        j->hn = hn; j->stage = ST_TPL; j->ti = 0;
        return (int64_t)hn * 16;
    }
    case ST_TPL: {
        while (j->ti < j->nt && !j->used[j->ti]) j->ti++;
        if (j->ti == j->nt) { j->stage = ST_HEAD; return 0; }
        int64_t i = j->ti++;
        tpl *t = &j->tpls[i];
        memcpy(c->pl, j->snap[i], sizeof c->pl);              /* just after its kind, rate and length */
        int ok = t->kind == 0 ? modal(c, t, 1) : looped(c, t, j->bands, (int)j->nb, (uint64_t)(2 * i + 1), 1);
        if (!ok) { if (!c->bad) c->bad = TINE_EBANK; return -1; }
        return (int64_t)t->n * 64;
    }
    case ST_HEAD:
        memcpy(c->pl, j->at, sizeof j->at);
        if (!piece_head(c, j)) return -1;
        j->mark = c->used;
        j->ds = tine_zeros(c, (size_t)j->L); j->da = tine_zeros(c, (size_t)j->L);
        if (c->bad) return -1;
        j->cpi = j->cn = j->cdq = j->clen = -1; j->ccap = 0; j->cache = 0;
        j->stage = ST_EV;
        return j->L / 16;
    case ST_EV:
        if (j->e == j->nev) { j->stage = ST_DRY; return 0; }
        j->e++;
        { int64_t r = piece_event(c, j, 1, 0); return r ? r : -1; }
    case ST_DRY: {
        double k[5]; butter2(j->hp, 1, k);
        biquad(j->ds, (int)j->L, k, 0);
        for (int64_t i = 0; i < j->L; i++) j->ds[i] = j->ds[i] + j->da[i];
        if (cv_load(j->H, j->hn)) { c->bad = TINE_EBANK; return -1; }
        j->blk = tine_zeros(c, 2 * CV_B);         /* in the arena: a core's stack is small */
        if (c->bad) return -1;
        j->i = 0; j->stage = ST_WET;
        return j->L * 2;
    }
    case ST_WET: {
        if (j->i >= j->L) {
            if (j->loop)
                for (int64_t i = j->frames; i < j->L; i += j->frames)
                    for (int64_t k = 0; k < j->frames && i + k < j->L; k++) j->da[k] = j->da[k] + j->da[i + k];
            j->i = 0; j->stage = ST_OUT;
            return j->L - j->frames;
        }
        double *blk = j->blk, *wet = blk + CV_B; int64_t i = j->i;
        for (int k = 0; k < CV_B; k++) blk[k] = i + k < j->L ? j->ds[i + k] : 0.0;
        cv_block(blk, wet);
        for (int k = 0; k < CV_B && i + k < j->L; k++) j->da[i + k] = j->ds[i + k] + wet[k] * j->rg;   /* mono */
        j->i += CV_B;
        return (int64_t)CV_B * 24;
    }
    case ST_OUT: {
        int64_t end = j->i + 65536 < j->frames ? j->i + 65536 : j->frames;
        for (int64_t t = j->i; t < end; t++) {
            int64_t src = t - j->roll; if (src < 0) src += j->frames;
            double y = j->da[src] * j->G;
            if (j->fi > 1 && t < j->fi) y = y * ((double)t / (double)(j->fi - 1));
            if (j->fo > 1 && t >= j->frames - j->fo) y = y * (1.0 - (double)(t - (j->frames - j->fo)) / (double)(j->fo - 1));
            double q = y * 32768.0;
            q = (q + 6755399441055744.0) - 6755399441055744.0;
            if (!(q >= -32767.0)) q = -32767.0;
            if (q > 32767.0) q = 32767.0;
            j->out[t] = (int16_t)q;
        }
        int64_t cost = end - j->i;
        j->i = end;
        if (end == j->frames) { c->used = j->mark; j->stage = ST_DONE; }
        return cost;
    }
    }
    return 0;
}

static tine_job *job_of(void *work) { return (tine_job *)(((uintptr_t)work + 15) & ~(uintptr_t)15); }

static int64_t start(tine_job *j, const uint8_t *bank, size_t len, int which, int16_t *out, int64_t cap, size_t wsize, size_t skew)
{
    memset(j, 0, sizeof *j);
    tine_ctx *c = &j->c;
    c->mem = (uint8_t *)j + sizeof *j; c->cap = wsize - skew - sizeof *j;
    j->stage = ST_DONE; j->which = which; j->out = out; j->cap = cap;
    if (len < 5 || memcmp(bank, "TINE", 4) || bank[4] != P_COUNT) return TINE_EBANK;
    size_t p = 5;
    for (int k = 0; k < P_COUNT; k++) {
        if (len - p < 5) return TINE_EBANK;
        int w = bank[p]; uint32_t n = (uint32_t)bank[p + 1] | (uint32_t)bank[p + 2] << 8 | (uint32_t)bank[p + 3] << 16 | (uint32_t)bank[p + 4] << 24;
        p += 5;
        if (!(w == 1 || w == 2 || w == 4 || w == 8) || (uint64_t)w * n > len - p) return TINE_EBANK;
        if (n && (w == 8) != (k == P_F64)) return TINE_EBANK;        /* values fit 32 bits but the f64 plane's */
        c->pl[k].p = bank + p; c->pl[k].n = n; c->pl[k].w = w; p += (size_t)w * n;
    }
    if (get(c, P_HDR) != 1) return TINE_EBANK;      /* the version */
    int64_t nt = get(c, P_HDR), npc = get(c, P_HDR), npt = get(c, P_HDR), nb = get(c, P_HDR);
    if (c->bad || !(nt >= 0 && nt <= 4096 && npc >= 0 && npc <= 4096 && npt >= 0 && npt <= 64 && nb >= 2 && nb <= 1024)) return TINE_EBANK;
    j->nt = nt; j->npt = npt; j->nb = nb;
    j->bands = tine_alloc(c, sizeof(int64_t) * (size_t)nb);
    j->tpls = tine_alloc(c, sizeof(tpl) * (size_t)(nt ? nt : 1));
    j->snap = tine_alloc(c, sizeof(plane) * P_COUNT * (size_t)(nt ? nt : 1));
    j->used = tine_alloc(c, (size_t)(nt ? nt : 1));
    j->pats = tine_alloc(c, sizeof(patch) * (size_t)(npt ? npt : 1));
    if (c->bad) return c->bad;
    int64_t *bands = j->bands;
    for (int64_t i = 0; i < nb; i++) { bands[i] = get(c, P_HDR); if (!(bands[i] >= 0 && bands[i] <= 1000000 && (i == 0 || bands[i] >= bands[i - 1]))) return TINE_EBANK; }
    for (int64_t i = 0; i < nt; i++) {
        int64_t kind = get(c, P_HDR), rate = get(c, P_HDR), n = get(c, P_HDR);
        if (c->bad || !(rate >= 8000 && rate <= 192000 && n > 0 && n <= 60 * rate)) return c->bad ? c->bad : TINE_EBANK;
        tpl *t = &j->tpls[i]; t->n = (int)n; t->rate = (int)rate; t->a = t->b = 0; t->x = 0; t->kind = (int)kind;
        memcpy(j->snap[i], c->pl, sizeof c->pl); j->used[i] = 0;
        int ok = kind == 0 ? modal(c, t, 0) : kind == 1 ? looped(c, t, bands, (int)nb, (uint64_t)(2 * i + 1), 0) : 0;
        if (!ok) return c->bad ? c->bad : TINE_EBANK;
    }
    for (int64_t i = 0; i < npt; i++) if (!read_patch(c, &j->pats[i])) return c->bad ? c->bad : TINE_EBANK;
    for (int64_t i = 0; i < npt; i++) {
        patch *q = &j->pats[i];
        if (!(fin(q->gain) && fin(q->tilt) && fin(q->extra) && q->tau > 0 && fin(q->tau) && fin(q->decay) && fin(q->release) && fin(q->pm_depth) && fin(q->pm_rate)
              && q->vref > 0 && fin(q->vref) && fin(q->vexp) && fin(q->part) && q->fade >= 0)) return TINE_EBANK;
        for (int k = 0; k < q->ntaps; k++) if (!fin(q->taps[k])) return TINE_EBANK;
        for (int k = 0; k < q->npart; k++) if (!(fin(q->pt[k].ratio) && fin(q->pt[k].amp) && fin(q->pt[k].ph0) && fin(q->pt[k].dec) && q->pt[k].pm >= -1 && q->pt[k].pm <= 1)) return TINE_EBANK;
    }
    int64_t rl = get(c, P_HDR);
    if (c->bad || !(rl > 0 && rl <= 65536)) return TINE_EBANK;
    j->rl = rl; j->rec = tine_alloc(c, (size_t)rl);
    if (c->bad) return c->bad;
    for (int64_t i = 0; i < rl; i++) j->rec[i] = (uint8_t)get(c, P_ROOM);
    if (c->bad) return c->bad;
    for (int64_t k = 0; k < npc; k++) {
        memcpy(j->at, c->pl, sizeof j->at);       /* ST_HEAD reads the header again from here */
        if (!piece_head(c, j)) return c->bad;
        for (int64_t e = 0; e < j->nev; e++) if (!piece_event(c, j, 0, k == which ? j->used : 0)) return c->bad;
        if (k != which) continue;
        if (cap < j->frames) return TINE_EMEM;
        j->stage = ST_ROOM;
        return j->frames;
    }
    return TINE_EBANK;
}

int64_t tine_start(const uint8_t *bank, size_t len, int which, int16_t *out, int64_t cap, void *work, size_t wsize)
{
    tine_job *j = job_of(work);
    size_t skew = (size_t)((uint8_t *)j - (uint8_t *)work);
    if (wsize < skew + sizeof *j) return TINE_EMEM;
    int64_t r = start(j, bank, len, which, out, cap, wsize, skew);
    if (r < 0) { j->c.bad = (int)r; j->stage = ST_DONE; }
    return r;
}

int tine_step(void *work, int64_t budget)
{
    tine_job *j = job_of(work);
    if (j->c.bad) return j->c.bad;
    int64_t spent = 0;
    while (j->stage != ST_DONE) {
        int64_t r = job_item(j);
        if (r < 0 || j->c.bad) { if (!j->c.bad) j->c.bad = TINE_EBANK; return j->c.bad; }
        spent += r;
        if (spent >= budget && j->stage != ST_DONE) return 0;
    }
    return 1;
}

/* The number of samples of piece `which` written to out, or TINE_EBANK / TINE_EMEM.
 * work: the arena (a few hundred MB for long pieces; FORMAT.md, "Memory"). */
int64_t tine_decode(const uint8_t *bank, size_t len, int which, int16_t *out, int64_t cap, void *work, size_t wsize)
{
    int64_t n = tine_start(bank, len, which, out, cap, work, wsize);
    if (n < 0) return n;
    int r = tine_step(work, INT64_MAX);
    return r < 0 ? r : n;
}

#ifdef TINE_MAIN
#include <stdio.h>
#include <stdlib.h>
/* tine BANK PIECE OUT.raw: piece as 16-bit little-endian PCM */
int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: tine BANK PIECE OUT\n"); return 2; }
    FILE *f = fopen(argv[1], "rb"); if (!f) return 2;
    fseek(f, 0, SEEK_END); long n = ftell(f); fseek(f, 0, SEEK_SET);
    uint8_t *b = malloc((size_t)n + 1);
    if (!b || fread(b, 1, (size_t)n, f) != (size_t)n) { fclose(f); free(b); return 2; }
    fclose(f);
    const char *mb = getenv("TINE_WORK_MB");
    size_t ws = (size_t)(mb ? atol(mb) : 1024) << 20; void *w = malloc(ws);
    int64_t cap = (int64_t)3600 * TINE_S; int16_t *o = malloc(sizeof(int16_t) * (size_t)cap);
    const char *st = getenv("TINE_STEP");      /* a budget: render a step at a time */
    int64_t r = TINE_EMEM;
    if (w && o && st) {
        r = tine_start(b, (size_t)n, atoi(argv[2]), o, cap, w, ws);
        int s = 0;
        while (r >= 0 && (s = tine_step(w, atoll(st))) == 0) {}
        if (s < 0) r = s;
    } else if (w && o) r = tine_decode(b, (size_t)n, atoi(argv[2]), o, cap, w, ws);
#ifdef TINE_DEBUG
    if (r < 0) fprintf(stderr, "line %d\n", tine_line);
#endif
    int rc = 0;
    if (r < 0) { fprintf(stderr, "tine: error %lld\n", (long long)r); rc = 1; }
    else if ((f = fopen(argv[3], "wb"))) { fwrite(o, 2, (size_t)r, f); fclose(f); }
    else rc = 2;
    free(b); free(w); free(o);
    return rc;
}
#endif
