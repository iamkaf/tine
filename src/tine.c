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




/* ---- what one piece leaves the next of the same bank (tine_keep) ---- */
static struct {
    uint8_t *mem; size_t size;                /* the caller's, for the templates */
    uint64_t hash, len; int64_t nt;           /* the bank they are of */
    uint8_t rec[65536]; int64_t rl, hn;       /* the room whose response the convolution holds, if rl */
    uint32_t count, room;                     /* templates and responses made so far; the response's number in that order */
} tk;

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
/* without a branch or an integer, so a loop of them runs as vectors: floor
   by rounding to an integer (x + R - R, |x| < 2^51) and stepping down if above */
static inline void dsincos_(double th, double *s, double *co)
{
    const double R = 6755399441055744.0;
    th = th > -1e15 && th < 1e15 ? th : 0.0;
    double y = th * TINE_2OPI + 0.5, k = (y + R) - R; k = k > y ? k - 1.0 : k;
    double r = (th - k * TINE_PIO2_HI) - k * TINE_PIO2_LO;
    double k4 = k * 0.25, f4 = (k4 + R) - R; f4 = f4 > k4 ? f4 - 1.0 : f4;
    double q = k - 4.0 * f4;                      /* k mod 4 */
    double s0 = ssin(r), c0 = scos(r);
    *s = q == 0.0 ? s0 : q == 1.0 ? c0 : q == 2.0 ? -s0 : -c0;
    *co = q == 0.0 ? c0 : q == 1.0 ? -s0 : q == 2.0 ? -c0 : s0;
}
static void dsincos(double th, double *s, double *co) { dsincos_(th, s, co); }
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

/* z_i = A p^i in blocks of 64, one i at a time (as phasor in tine.py) */
typedef struct { double Rr[64], Ri[64], Pr, Pi, Br, Bi; int64_t i; } phz;
static void phz_init(phz *z, double Ar, double Ai, double pr, double pi)
{
    z->Rr[0] = 1.0; z->Ri[0] = 0.0;
    for (int j = 1; j < 64; j++) { z->Rr[j] = z->Rr[j - 1] * pr - z->Ri[j - 1] * pi; z->Ri[j] = z->Rr[j - 1] * pi + z->Ri[j - 1] * pr; }
    z->Pr = z->Rr[63] * pr - z->Ri[63] * pi; z->Pi = z->Rr[63] * pi + z->Ri[63] * pr;
    z->Br = Ar; z->Bi = Ai; z->i = 0;
}
static void phz_adv(phz *z)                     /* to the next block of 64 */
{
    double t = z->Br * z->Pr - z->Bi * z->Pi; z->Bi = z->Br * z->Pi + z->Bi * z->Pr; z->Br = t;
}
static void phz_next(phz *z, double *zr, double *zi)
{
    int j = (int)(z->i & 63);
    if (!j && z->i) { double t = z->Br * z->Pr - z->Bi * z->Pi; z->Bi = z->Br * z->Pi + z->Bi * z->Pr; z->Br = t; }
    *zr = z->Br * z->Rr[j] - z->Bi * z->Ri[j];
    *zi = z->Br * z->Ri[j] + z->Bi * z->Rr[j];
    z->i++;
}

/* ---- FFT of a power of two, a butterfly at a time ----
 * Twiddles by stage: wc[h + j] + i ws[h + j] = exp(-i pi j / h), for the stage
 * that joins halves of h, so one table of n serves every size up to n, and a
 * stage reads them in a row (twid_run makes it). */
typedef struct { double *re, *im; const double *wc, *ws; int n, inv, phase, i, jr, size, b; } rfft;
static void rfft_set(rfft *f, double *re, double *im, int n, const double *wc, const double *ws, int inv)
{
    f->re = re; f->im = im; f->wc = wc; f->ws = ws; f->n = n; f->inv = inv;
    f->phase = 0; f->i = 0; f->jr = 0; f->size = 2; f->b = 0;
}
static int rfft_run(meter *m, rfft *f)
{
    double *re = f->re, *im = f->im; int n = f->n;
    if (f->phase == 0) {                          /* bit reversal */
        CHUNKS(m, f->i, n, 1) {
            int j = f->jr;
            if (j > i) { double t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
            int k = n >> 1;
            while (k && (j & k)) { j ^= k; k >>= 1; }
            f->jr = j | k;
        }
        f->phase = 1;
    }
    for (; f->size <= n; f->size *= 2, f->b = 0) {
        int h = f->size / 2, lh = 0;
        while ((1 << lh) < h) lh++;
        const double *restrict wc = f->wc + h, *restrict ws = f->ws + h; double sg = f->inv ? 1.0 : -1.0;
        while (f->b < n / 2) {                    /* 64 butterflies at a time */
            if (MORE(m, 300)) return 0;
            int b0 = f->b, nb = n / 2 - b0 < 64 ? n / 2 - b0 : 64;
            if (h >= 64) {                        /* all in one group, in a row */
                int s = (b0 >> lh) * f->size, j0 = b0 & (h - 1);
                double *restrict xr = re + s + j0, *restrict xi = im + s + j0, *restrict yr = xr + h, *restrict yi = xi + h;
                const double *restrict c = wc + j0, *restrict d = ws + j0;
                for (int q = 0; q < 64; q++) {
                    double wr = c[q], wi = sg * d[q];
                    double br = yr[q], bi = yi[q], tr = wr * br - wi * bi, ti = wr * bi + wi * br, ar = xr[q], ai = xi[q];
                    xr[q] = ar + tr; xi[q] = ai + ti; yr[q] = ar - tr; yi[q] = ai - ti;
                }
            } else
                for (int s = (b0 >> lh) * f->size, e = s + 2 * nb; s < e; s += f->size)
                    for (int j = 0; j < h; j++) {
                        double wr = wc[j], wi = sg * ws[j];
                        double br = re[s + j + h], bi = im[s + j + h], tr = wr * br - wi * bi, ti = wr * bi + wi * br, ar = re[s + j], ai = im[s + j];
                        re[s + j] = ar + tr; im[s + j] = ai + ti; re[s + j + h] = ar - tr; im[s + j + h] = ai - ti;
                    }
            f->b = b0 + nb;
        }
    }
    return 1;
}

/* ---- IIR: one biquad, transposed direct form II, double ---- */
static void butter2(double fc, int high, double *k)
{
    double K = dsin(TINE_PI * fc / TINE_S) / dcos(TINE_PI * fc / TINE_S);
    double norm = 1.0 / (1.0 + TINE_SQRT2 * K + K * K);
    double a1 = 2.0 * (K * K - 1.0) * norm, a2 = (1.0 - TINE_SQRT2 * K + K * K) * norm;
    if (high) { k[0] = norm; k[1] = -2.0 * norm; k[2] = norm; }
    else { double b0 = K * K * norm; k[0] = b0; k[1] = 2.0 * b0; k[2] = b0; }
    k[3] = a1; k[4] = a2;
}
static double biquad1(const double *k, double *z, double v)
{
    double y = k[0] * v + z[0];
    z[0] = k[1] * v - k[3] * y + z[1];
    z[1] = k[2] * v - k[4] * y;
    return y;
}

/* ---- templates, read ---- */
typedef struct { float *x; int n, rate, a, b, kind, hn, ln; } tpl;     /* x: the note, kept in float; a looped one's head and loop lengths */

static int modal_parse(tine_ctx *c, tpl *t)
{
    int n = t->n;
    double f0 = getf64(c), B = getf64(c), q = getf64(c), dbs = getf64(c);
    int64_t phb = get(c, P_HDR), s = get(c, P_HDR), cf = get(c, P_HDR), npart = get(c, P_HDR);
    BAD(!(s >= 0 && cf > 0 && s + cf <= n && phb >= 0 && phb <= 16 && npart >= 0 && npart <= 100000));
    BAD(!(fin(f0) && fin(B) && fin(q) && fin(dbs)));
    skip(c, P_ATT, s + cf);
    int64_t k = 0;
    for (int64_t p = 0; p < npart; p++) {
        k += get(c, P_K); int64_t J = get(c, P_J);
        BAD(c->bad || !(k > 0 && k < 100000 && J > 0 && J <= 16));
        skip(c, P_DECAY, J); skip(c, P_DFREQ, J); skip(c, P_MDB, J); skip(c, P_MPH, J);
    }
    return !c->bad;
}
static int segment_parse(tine_ctx *c, int N, int nbands, int env)
{
    int H = N / 2 + 1;
    int64_t nl = get(c, P_HDR);
    BAD(c->bad || !(nl >= 0 && nl <= H));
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
static int looped_parse(tine_ctx *c, tpl *t, int nbands)
{
    int64_t a = get(c, P_HDR), b = get(c, P_HDR), cf = get(c, P_HDR); double dbs = getf64(c); int64_t phb = get(c, P_HDR);
    BAD(c->bad || !(cf > 0 && a >= 0 && a + cf <= t->n && a < b && b - a >= cf && b - a <= 4 * TINE_S * 4 && phb >= 0 && phb <= 16 && fin(dbs)));
    t->a = (int)a; t->b = (int)b; t->hn = (int)(a + cf); t->ln = (int)(b - a);
    if (!segment_parse(c, (int)(a + cf), nbands, 1)) return 0;
    return segment_parse(c, (int)(b - a), nbands, 0);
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
static int release_start(double dur, int length)
{
    double d = dur * 48000.0; int64_t i0 = d < 4e15 ? (int64_t)dfloor(d) : length;
    while (i0 > 0 && (double)(i0 - 1) / 48000.0 - dur > 0.0) i0--;
    while (i0 < length && !((double)i0 / 48000.0 - dur > 0.0)) i0++;
    return (int)(i0 < length ? i0 : length);
}

/* ---- events, read ---- */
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
/* a template's event, read and checked: its length, and its template in *key */
static int64_t sampled_parse(tine_ctx *c, int nt, int64_t *key)
{
    int64_t k = get(c, P_KEY), length = get(c, P_HDR), pk = get(c, P_HDR);
    BAD(c->bad || !(k >= 0 && k < nt && length > 0 && length <= 60 * TINE_S && pk >= 0 && pk <= length));
    *key = k;
    double r0 = getf32(c, P_RATE), p0 = (double)get(c, P_POS0) / 256.0;
    BAD(c->bad || !(fin(r0) && fin(p0)));
    if (pk) {
        BAD(pk < 2);
        int64_t at = 0, last = 0;
        for (int64_t i = 0; i < pk; i++) { at += get(c, P_PCDT); BAD(c->bad || (i && !(at * 96 > last))); last = at * 96; }
        skip(c, P_PCC, pk);
    }
    int64_t tone = get(c, P_TONE);
    if (tone) { double fc = (double)get(c, P_TONE) * 8.0; skip(c, P_TONE, 1); BAD(c->bad || !(fc > 0 && fc < TINE_S / 2)); }
    int64_t gn = get(c, P_GN);
    BAD(c->bad || !(gn >= 2 && gn <= 1000000));
    int64_t at = 0, last = 0;
    for (int64_t i = 0; i < gn; i++) { at += get(c, P_GDT); BAD(c->bad || (i && !(at * 240 > last))); last = at * 240; }
    skip(c, P_GDB, gn);
    return c->bad ? 0 : length;
}

/* ---- templates, made a step at a time ---- */
/* the FFTs' twiddles (rfft), for sizes up to n, made once a piece by the
   first template that needs them */
typedef struct { double *c, *s; int n, i, ready; } twid;
static int twid_run(meter *m, twid *w)
{
    int n = w->n;
    for (; w->i < n / 2; w->i++) {                /* the last stage's, by octant, */
        if (MORE(m, 30)) return 0;
        int k = w->i, j = k <= n / 4 ? k : n / 2 - k; double cc, ss;
        const double step = 6.283185307179586476925286766559 / n;
        if (j <= n / 8) { cc = scos(j * step); ss = ssin(j * step); }
        else { int q = n / 4 - j; cc = ssin(q * step); ss = scos(q * step); }
        w->c[n / 2 + k] = k <= n / 4 ? cc : -cc; w->s[n / 2 + k] = ss;
    }
    CHUNKS(m, w->i, n, 2) {                        /* and each earlier stage's, every other one of the next's */
        int64_t k = n - 1 - i;
        if (k >= 1 && k < n / 2) { w->c[k] = w->c[2 * k]; w->s[k] = w->s[2 * k]; }
    }
    w->ready = 1;
    return 1;
}
/* Bluestein's tables for one length (chirp, the chirp's transform),
   made once and kept: templates share their lengths */
typedef struct { int N, M, ready; double *qs, *qc, *br, *bi; } blu;
static blu *blu_find(blu *bl, int nbl, int N)
{
    for (int k = 0; k < nbl; k++) if (bl[k].N == N) return &bl[k];
    return 0;
}

/* lines and noise over N samples, periodic in N, into out */
typedef struct {
    int N, H, rate, nbands, env, phb, phase, i, bnd; uint64_t seed;
    const int64_t *bands; double dbs, *out;
    double *hr, *hi, *nr, *ni, *zr, *zi, *noise; uint8_t *taken;
    int64_t nl, bin, qb, hop, nf; plane pb; pcg64 g;
    int M; double *qs, *qc, *br, *bi, *ar, *ai; rfft f;
    double *xp, *ge; int jl; blu *bc; twid *tw;
    size_t mark;
} seg;
static void seg_set(seg *s, int N, int rate, const int64_t *bands, int nbands, double dbs, int phb, uint64_t seed, int env, double *out, blu *bc, twid *tw)
{
    s->bc = bc; s->tw = tw; s->N = N; s->H = N / 2 + 1; s->rate = rate; s->bands = bands; s->nbands = nbands; s->dbs = dbs; s->phb = phb;
    s->seed = seed; s->env = env; s->out = out; s->phase = 0;
}
static int seg_run(tine_ctx *c, meter *m, seg *s)
{
    int N = s->N, H = s->H;
    switch (s->phase) {
    case 0:
        s->nl = get(c, P_HDR);
        s->mark = c->used;
        s->hr = tine_alloc(c, sizeof(double) * (size_t)H); s->hi = tine_alloc(c, sizeof(double) * (size_t)H);
        s->nr = tine_alloc(c, sizeof(double) * (size_t)H); s->ni = tine_alloc(c, sizeof(double) * (size_t)H);
        s->taken = tine_alloc(c, (size_t)H);
        s->zr = tine_alloc(c, sizeof(double) * (size_t)N); s->zi = tine_alloc(c, sizeof(double) * (size_t)N);
        s->noise = tine_alloc(c, sizeof(double) * (size_t)N);
        if (c->bad) return -1;
        s->i = 0; s->phase = 1;
        /* fall through */
    case 1:                                       /* clear */
        CHUNKS(m, s->i, H, 3) {
            s->hr[i] = 0; s->hi[i] = 0; s->nr[i] = 0; s->ni[i] = 0; s->taken[i] = 0;
        }
        s->pb = c->pl[P_BIN]; s->bin = 0; s->i = 0; s->phase = 2;
        /* fall through */
    case 2:                                       /* the planes hold all bins, then all levels, then all phases */
        CHUNKS(m, s->i, s->nl, 4) {
            s->bin += get(c, P_BIN); s->taken[s->bin] = 1;
        }
        c->pl[P_BIN] = s->pb; s->bin = 0; s->i = 0; s->phase = 3;
        /* fall through */
    case 3:
        for (; s->i < s->nl; s->i++) {
            if (MORE(m, 120)) return 0;
            s->bin += get(c, P_BIN);
            double mag = dexp((double)get(c, P_LDB) * (s->dbs * TINE_LN10_20)), ps, pc;
            dsincos((double)get(c, P_LPH) * (TINE_2PI / (double)(1 << s->phb)), &ps, &pc);
            s->hr[s->bin] = mag * pc; s->hi[s->bin] = mag * ps;
        }
        s->taken[0] = 1;
        s->qb = 0; s->bnd = 0; s->phase = 4;
        /* fall through */
    case 4:                                       /* noise: a level per band */
        for (; s->bnd < s->nbands - 1; s->bnd++) {
            int64_t lo = (s->bands[s->bnd] * N + s->rate - 1) / s->rate, hi_ = (s->bands[s->bnd + 1] * N + s->rate - 1) / s->rate;
            if (lo > H) lo = H;
            if (hi_ > H) hi_ = H;
            if (MORE(m, 60 + (hi_ > lo ? hi_ - lo : 0))) return 0;
            s->qb += get(c, P_NB);
            double amp = dexp((double)s->qb * TINE_LN10_20);
            for (int64_t k = lo; k < hi_; k++) if (!s->taken[k]) s->nr[k] = amp;
        }
        s->g.s.hi = 0; s->g.s.lo = s->seed; s->g.inc.hi = 0; s->g.inc.lo = 0xda3e39cb94b95bdbull;
        s->i = 0; s->phase = 5;
        /* fall through */
    case 5:                                       /* and phases from the segment's generator */
        CHUNKS(m, s->i, H, 60) {
            double u = (double)(pcg_next(&s->g) >> 11) * (1.0 / 9007199254740992.0), us, uc;
            dsincos(u * TINE_2PI, &us, &uc);
            double a = s->nr[i]; s->nr[i] = a * uc; s->ni[i] = a * us;
        }
        /* Bluestein for N: twiddles, chirp and the chirp's transform */
        s->M = 1; while (s->M < 2 * N - 1) s->M *= 2;
        if (s->M > s->tw->n) { c->bad = TINE_EBANK; return -1; }
        {
            size_t M = (size_t)s->M; blu *bc = s->bc;
            if (bc) { s->br = bc->br; s->bi = bc->bi; s->qs = bc->qs; s->qc = bc->qc; }
            else {
                s->br = tine_alloc(c, sizeof(double) * M); s->bi = tine_alloc(c, sizeof(double) * M);
                s->qs = tine_alloc(c, sizeof(double) * (size_t)N); s->qc = tine_alloc(c, sizeof(double) * (size_t)N);
            }
            s->ar = tine_alloc(c, sizeof(double) * M); s->ai = tine_alloc(c, sizeof(double) * M);
        }
        if (c->bad) return -1;
        s->phase = 6;
        /* fall through */
    case 6:
        if (!s->tw->ready && !twid_run(m, s->tw)) return 0;
        s->i = 0; s->phase = s->bc && s->bc->ready ? 10 : 7;
        if (s->phase == 10) goto spectra;
        /* fall through */
    case 7:
        CHUNKS(m, s->i, s->M, 2) {
            s->br[i] = 0.0; s->bi[i] = 0.0;
        }
        s->i = 0; s->phase = 8;
        /* fall through */
    case 8:
        CHUNKS(m, s->i, N, 40) {
            int k = i;
            uint64_t r = ((uint64_t)k * (uint64_t)k) % (2 * (uint64_t)N);
            dsincos((double)r * (TINE_PI / N), &s->qs[k], &s->qc[k]);
            s->br[k] = s->qc[k]; s->bi[k] = -s->qs[k];
            if (k) { s->br[s->M - k] = s->qc[k]; s->bi[s->M - k] = -s->qs[k]; }
        }
        rfft_set(&s->f, s->br, s->bi, s->M, s->tw->c, s->tw->s, 0); s->phase = 9;
        /* fall through */
    case 9:
        if (!rfft_run(m, &s->f)) return 0;
        if (s->bc) s->bc->ready = 1;
        s->i = 0; s->phase = 10;
        /* fall through */
    case 10:                                      /* both spectra hermitian: lines + i noise */
    spectra:
        CHUNKS(m, s->i, N, 5) {
            int k = i, top = (N - 1) / 2;
            double a = 0, b = 0, g = 0, h = 0;
            if (k < H) { a = s->hr[k]; b = s->hi[k]; g = s->nr[k]; h = s->ni[k]; }
            if (k == 0 || (N % 2 == 0 && k == N / 2)) { b = 0.0; h = 0.0; }
            if (k >= N - top && k > 0) { a = s->hr[N - k]; b = -s->hi[N - k]; g = s->nr[N - k]; h = -s->ni[N - k]; }
            s->zr[k] = a - h; s->zi[k] = b + g;
        }
        s->i = 0; s->phase = 11;
        /* fall through */
    case 11:                                      /* the inverse transform, Bluestein's */
        CHUNKS(m, s->i, s->M, 3) {
            int k = i;
            if (k < N) { s->ar[k] = s->zr[k] * s->qc[k] - s->zi[k] * s->qs[k]; s->ai[k] = s->zr[k] * s->qs[k] + s->zi[k] * s->qc[k]; }
            else { s->ar[k] = 0.0; s->ai[k] = 0.0; }
        }
        rfft_set(&s->f, s->ar, s->ai, s->M, s->tw->c, s->tw->s, 0); s->phase = 12;
        /* fall through */
    case 12:
        if (!rfft_run(m, &s->f)) return 0;
        s->i = 0; s->phase = 13;
        /* fall through */
    case 13:
        CHUNKS(m, s->i, s->M, 1) {
            int k = i;
            double Cr = s->ar[k] * s->br[k] - s->ai[k] * s->bi[k], Ci = s->ar[k] * s->bi[k] + s->ai[k] * s->br[k];
            s->ar[k] = Cr; s->ai[k] = Ci;
        }
        rfft_set(&s->f, s->ar, s->ai, s->M, s->tw->c, s->tw->s, 1); s->phase = 14;
        /* fall through */
    case 14:
        if (!rfft_run(m, &s->f)) return 0;
        s->i = 0; s->phase = 15;
        /* fall through */
    case 15:
        CHUNKS(m, s->i, N, 2) {
            int k = i; double sc = 1.0 / s->M;
            double cr = s->ar[k] * sc, ci = s->ai[k] * sc;
            s->out[k] = s->qc[k] * cr - s->qs[k] * ci; s->noise[k] = s->qc[k] * ci + s->qs[k] * cr;
        }
        s->phase = 16;
        /* fall through */
    case 16:                                      /* the head's noise under its envelope */
        if (s->env) {
            s->hop = get(c, P_HDR); s->nf = get(c, P_HDR);
            s->xp = tine_alloc(c, sizeof(double) * (size_t)s->nf); s->ge = tine_alloc(c, sizeof(double) * (size_t)s->nf);
            if (c->bad) return -1;
            s->qb = 0; s->i = 0; s->phase = 17;
        } else { s->i = 0; s->phase = 19; return seg_run(c, m, s); }
        /* fall through */
    case 17:
        for (; s->i < s->nf; s->i++) {
            if (MORE(m, 40)) return 0;
            s->qb += get(c, P_NE); s->xp[s->i] = (double)(s->i * s->hop + s->hop / 2); s->ge[s->i] = dexp((double)s->qb * TINE_LN10_20);
        }
        s->i = 0; s->jl = 0; s->phase = 18;
        /* fall through */
    case 18:
        CHUNKS(m, s->i, N, 5) {
            s->noise[i] = s->noise[i] * lin((double)i, s->xp, s->ge, (int)s->nf, &s->jl);
        }
        s->i = 0; s->phase = 19;
        /* fall through */
    case 19:
        CHUNKS(m, s->i, N, 2) {
            s->out[i] = s->out[i] + s->noise[i];
        }
        c->used = s->mark;
        s->phase = 20;
        /* fall through */
    default:
        return 1;
    }
}

/* a template, made into t->x (its floats, already placed) */
typedef struct {
    tpl *t; int phase, kind; int64_t i;
    /* modal */
    double f0, B, q, dbs, fk, Rr[64], Ri[64]; int64_t phb, s, cf, npart, p, k, J, jc, acc; int L, nb;
    double *y, *xa, *br, *bi;
    /* looped */
    int64_t a, b; double *head, *loop; seg sg;
    size_t mark;
} tsyn;
static int tsyn_run(tine_ctx *c, meter *m, tsyn *z, const int64_t *bands, int nbands, uint64_t seed, blu *bl, int nbl, twid *tw)
{
    tpl *t = z->t; int n = t->n;
    if (z->kind == 0) switch (z->phase) {
    case 0:
        z->f0 = getf64(c); z->B = getf64(c); z->q = getf64(c); z->dbs = getf64(c);
        z->phb = get(c, P_HDR); z->s = get(c, P_HDR); z->cf = get(c, P_HDR); z->npart = get(c, P_HDR);
        z->mark = c->used;
        z->y = tine_alloc(c, sizeof(double) * (size_t)n); z->xa = tine_alloc(c, sizeof(double) * (size_t)(z->s + z->cf));
        z->L = (int)(n - z->s); z->nb = (z->L + 63) / 64;
        z->br = tine_alloc(c, sizeof(double) * (size_t)z->nb); z->bi = tine_alloc(c, sizeof(double) * (size_t)z->nb);
        if (c->bad) return -1;
        z->i = 0; z->phase = 1;
        /* fall through */
    case 1:
        CHUNKS(m, z->i, n, 1) { z->y[i] = 0.0; }
        z->acc = 0; z->i = 0; z->phase = 2;
        /* fall through */
    case 2:                                       /* the attack */
        CHUNKS(m, z->i, z->s + z->cf, 3) { z->acc += get(c, P_ATT); z->xa[i] = (double)z->acc * z->q; }
        z->p = 0; z->k = 0; z->phase = 3;
        /* fall through */
    case 3:
    partial:
        if (z->p == z->npart) { z->i = 0; z->phase = 6; return tsyn_run(c, m, z, bands, nbands, seed, bl, nbl, tw); }
        if (MORE(m, 20)) return 0;
        z->k += get(c, P_K); z->J = get(c, P_J);
        z->fk = (double)z->k * z->f0 * dsqrt(1.0 + z->B * (double)z->k * (double)z->k);
        z->jc = 0; z->phase = 4;
        /* fall through */
    case 4:
    component:
        if (z->jc == z->J) { z->p++; z->phase = 3; goto partial; }
        if (MORE(m, 600 + 4 * (int64_t)z->nb)) return 0;
        {
            int rate = t->rate;
            double qd = (double)get(c, P_DECAY), qf = (double)get(c, P_DFREQ), mdb = (double)get(c, P_MDB), mph = (double)get(c, P_MPH);
            double d = dexp(qd * 0.01) / rate;
            double w = TINE_2PI * (z->fk + qf * 0.01) / rate;
            double mag = dexp(mdb * (z->dbs * TINE_LN10_20)), sp, cp;
            dsincos(mph * (TINE_2PI / (double)(1 << z->phb)), &sp, &cp);
            double wsv = w * (double)z->s; wsv = wsv - TINE_2PI * dfloor(wsv / TINE_2PI);
            double ss, cs; dsincos(wsv, &ss, &cs);
            double Ar = mag * cp, Ai = mag * sp;
            double Ar2 = Ar * cs - Ai * ss, Ai2 = Ar * ss + Ai * cs;
            double e = dexp(-d), sw, cw; dsincos(w, &sw, &cw);
            double pr = e * cw, pi = e * sw;
            z->Rr[0] = 1.0; z->Ri[0] = 0.0;
            for (int q = 1; q < 64; q++) { z->Rr[q] = z->Rr[q - 1] * pr - z->Ri[q - 1] * pi; z->Ri[q] = z->Rr[q - 1] * pi + z->Ri[q - 1] * pr; }
            double Pr = z->Rr[63] * pr - z->Ri[63] * pi, Pi = z->Rr[63] * pi + z->Ri[63] * pr;
            z->br[0] = Ar2; z->bi[0] = Ai2;
            for (int b = 1; b < z->nb; b++) { z->br[b] = z->br[b - 1] * Pr - z->bi[b - 1] * Pi; z->bi[b] = z->br[b - 1] * Pi + z->bi[b - 1] * Pr; }
        }
        z->i = 0; z->phase = 5;
        /* fall through */
    case 5:                                       /* a block of 64 at a time, each sample as one sum */
        for (int64_t i; (i = z->i) < z->L; z->i = i + 64) {
            if (MORE(m, 48)) return 0;
            double *restrict ys = z->y + z->s + i; const double *restrict Rr = z->Rr, *restrict Ri = z->Ri;
            double cr = z->br[i >> 6], ci = z->bi[i >> 6];
            int nn = z->L - i < 64 ? (int)(z->L - i) : 64;
            for (int q = 0; q < nn; q++) ys[q] = ys[q] + (cr * Rr[q] - ci * Ri[q]);
        }
        z->jc++; z->phase = 4;
        goto component;
    case 6:                                       /* the attack under, then the model */
        CHUNKS(m, z->i, n, 3) {
            double w = ((double)i - (double)z->s) / (double)z->cf; w = w < 0.0 ? 0.0 : w > 1.0 ? 1.0 : w;
            double xp = i < z->s + z->cf ? z->xa[i] : 0.0;
            t->x[i] = (float)(xp * (1.0 - w) + z->y[i] * w);
        }
        c->used = z->mark; z->phase = 7;
        /* fall through */
    default:
        return 1;
    }
    switch (z->phase) {                           /* looped */
    case 0: {
        z->a = get(c, P_HDR); z->b = get(c, P_HDR); z->cf = get(c, P_HDR); z->dbs = getf64(c); z->phb = get(c, P_HDR);
        z->mark = c->used;
        z->y = tine_alloc(c, sizeof(double) * (size_t)n);
        z->head = tine_alloc(c, sizeof(double) * (size_t)(z->a + z->cf)); z->loop = tine_alloc(c, sizeof(double) * (size_t)(z->b - z->a));
        if (c->bad) return -1;
        seg_set(&z->sg, (int)(z->a + z->cf), t->rate, bands, nbands, z->dbs, (int)z->phb, seed, 1, z->head, blu_find(bl, nbl, (int)(z->a + z->cf)), tw);
        z->phase = 1;
    }
        /* fall through */
    case 1: {
        int r = seg_run(c, m, &z->sg);
        if (r <= 0) return r;
        seg_set(&z->sg, (int)(z->b - z->a), t->rate, bands, nbands, z->dbs, (int)z->phb, seed + 1, 0, z->loop, blu_find(bl, nbl, (int)(z->b - z->a)), tw);
        z->phase = 2;
    }
        /* fall through */
    case 2: {
        int r = seg_run(c, m, &z->sg);
        if (r <= 0) return r;
        z->i = 0; z->phase = 3;
    }
        /* fall through */
    case 3:                                       /* the loop repeated */
        CHUNKS(m, z->i, n, 3) {
            int64_t L = z->b - z->a, q = (i - z->a) % L; if (q < 0) q += L;
            z->y[i] = z->loop[q];
        }
        z->i = 0; z->phase = 4;
        /* fall through */
    case 4:                                       /* under the head */
        for (; z->i < z->a + z->cf; z->i++) {
            if (MORE(m, 5)) return 0;
            int64_t i = z->i; double w = 1.0;
            if (i >= z->a) w = 0.5 + 0.5 * dcos(TINE_PI * (double)(i - z->a) / (double)z->cf);
            z->y[i] = z->head[i] + z->y[i] * (1.0 - w);
        }
        z->i = 0; z->phase = 5;
        /* fall through */
    case 5:
        CHUNKS(m, z->i, n, 1) { t->x[i] = (float)z->y[i]; }
        c->used = z->mark; z->phase = 6;
        /* fall through */
    default:
        return 1;
    }
}

/* ---- events, rendered a step at a time ---- */
/* a template's event, added into dst: a ring of W samples (W a power of two) */
typedef struct {
    int phase; int64_t i, length, pk, tone, gn, at, ac, frame, L, W; const tpl *t;
    double r0, p0, fc, kk, acc, z[2], k[5];
    double *x, *lo, *qt, *qc, *gt, *gd, *dst;
    curve qp, qg; size_t mark;
} sev;
static int sev_run(tine_ctx *c, meter *m, sev *e, const tpl *tpls)
{
    switch (e->phase) {
    case 0:
        e->t = &tpls[get(c, P_KEY)];
        e->length = get(c, P_HDR); e->pk = get(c, P_HDR);
        e->r0 = getf32(c, P_RATE); e->p0 = (double)get(c, P_POS0) / 256.0;
        e->mark = c->used;
        e->x = tine_alloc(c, sizeof(double) * (size_t)e->length);
        if (e->pk) { e->qt = tine_alloc(c, sizeof(double) * (size_t)e->pk); e->qc = tine_alloc(c, sizeof(double) * (size_t)e->pk); }
        if (c->bad) return -1;
        e->i = 0; e->at = 0; e->ac = 0; e->phase = 1;
        /* fall through */
    case 1:                                       /* the pitch's points */
        CHUNKS(m, e->i, e->pk, 4) {
            e->at += get(c, P_PCDT); e->ac += get(c, P_PCC);
            e->qt[i] = (double)(e->at * 96); e->qc[i] = (double)e->ac * 0.25;
        }
        e->tone = get(c, P_TONE);
        if (e->tone) { e->fc = (double)get(c, P_TONE) * 8.0; e->kk = (double)get(c, P_TONE) * 0.01; }
        e->gn = get(c, P_GN);
        e->gt = tine_alloc(c, sizeof(double) * (size_t)e->gn); e->gd = tine_alloc(c, sizeof(double) * (size_t)e->gn);
        if (c->bad) return -1;
        e->i = 0; e->at = 0; e->ac = 0; e->phase = 2;
        /* fall through */
    case 2:                                       /* the gain's */
        CHUNKS(m, e->i, e->gn, 4) {
            e->at += get(c, P_GDT); e->ac += get(c, P_GDB);
            e->gt[i] = (double)(e->at * 240); e->gd[i] = (double)e->ac * 0.1;
        }
        if (e->pk) curve_init(&e->qp, e->qt, e->qc, (int)e->pk, TINE_LN2_1200);
        curve_init(&e->qg, e->gt, e->gd, (int)e->gn, TINE_LN10_20);
        e->i = 0; e->acc = 0.0; e->phase = 3;
        /* fall through */
    case 3: {                                     /* the template, read at its positions */
        const tpl *t = e->t;
        double fa = (double)t->a, fb = (double)t->b, Lf = (double)(t->b - t->a);
        CHUNKS(m, e->i, e->length, 17) {
            if (i && e->pk) e->acc = e->acc + e->r0 * curve_at(&e->qp, i - 1);
            double p = e->pk ? (i ? e->p0 + e->acc : e->p0) : e->p0 + (double)i * e->r0;
            if (t->b > t->a && p >= fb) {
                double d = p - fb, kq = dfloor(d / Lf), q = d - kq * Lf;
                if (q < 0.0) q = q + Lf; else if (q >= Lf) q = q - Lf;
                p = fa + q;
            }
            e->x[i] = cubic(t, p);
        }
        e->i = 0;
        if (!e->tone) { e->phase = 7; break; }
        butter2(e->fc, 0, e->k);
        e->lo = tine_alloc(c, sizeof(double) * (size_t)e->length);
        if (c->bad) return -1;
        e->z[0] = e->z[1] = 0; e->phase = 4;
    }
        /* fall through */
    case 4:                                       /* the tone filter, forwards */
        CHUNKS(m, e->i, e->length, 10) { e->lo[i] = biquad1(e->k, e->z, e->x[i]); }
        e->z[0] = e->z[1] = 0; e->i = e->length - 1; e->phase = 5;
        /* fall through */
    case 5:                                       /* and back */
        while (e->i >= 0) {
            if (MORE(m, 10 * 64)) return 0;
            int64_t i = e->i, end = i >= 64 ? i - 64 : -1;
            for (; i > end; i--) e->lo[i] = biquad1(e->k, e->z, e->lo[i]);
            e->i = end;
        }
        e->i = 0; e->phase = 6;
        /* fall through */
    case 6:
        CHUNKS(m, e->i, e->length, 5) { e->x[i] = e->lo[i] + (e->x[i] - e->lo[i]) * e->kk; }
        e->i = 0; e->phase = 7;
        break;
    }
    if (e->phase == 7) {                          /* under the gain, into the ring */
        CHUNKS(m, e->i, e->length, 9) {
            double y = e->x[i] * curve_at(&e->qg, i);
            int64_t o = e->frame + i;
            if (o >= 0 && o < e->L) e->dst[o & (e->W - 1)] = e->dst[o & (e->W - 1)] + y;
        }
        c->used = e->mark; e->phase = 8;
    }
    return 1;
}

/* a patch's note: made into the cache (unless it is there), then added into dst under its tap */
typedef struct {
    int phase, pm_on, i0, fm; int64_t i, length, k, pi, n, v, tap, dq, frame, L, W;
    double f, g, *sa, *ca, *dst; phz za, zb, zc; size_t mark;
} nev;
static int nev_run(tine_ctx *c, meter *m, nev *e, const patch *pats, double *x, int64_t *key)
{
    const patch *p = &pats[e->pi];
    int64_t length = e->length;
    switch (e->phase) {
    case 0:
        if (key[0] == e->pi && key[1] == e->n && key[2] == e->dq && key[3] == length) { e->i = 0; e->phase = 7; break; }
        key[0] = -1;
        e->mark = c->used;
        e->f = 440.0 * dexp((double)(e->n - 69) * TINE_LN2_12);
        e->pm_on = p->pm_depth != 0.0;
        if (e->pm_on) {
            e->sa = tine_alloc(c, sizeof(double) * (size_t)length); e->ca = tine_alloc(c, sizeof(double) * (size_t)length);
            if (c->bad) return -1;
            double wa = TINE_2PI * p->pm_rate / 48000.0, f2 = e->f - TINE_2PI * dfloor(e->f / TINE_2PI);
            phz_init(&e->za, dcos(f2), dsin(f2), dcos(wa), dsin(wa));
        }
        e->i = 0; e->phase = 1;
        /* fall through */
    case 1:                                       /* the phase modulation, a block of the phasor at a time */
        if (e->pm_on)
            for (int64_t i0; (i0 = e->i) < length; e->i = i0 + 64) {
                if (MORE(m, 17 * 64)) return 0;
                phz *z = &e->za; if (i0) phz_adv(z);
                int nn = length - i0 < 64 ? (int)(length - i0) : 64; double Br = z->Br, Bi = z->Bi, dp = p->pm_depth;
                double *restrict sa = e->sa + i0, *restrict ca = e->ca + i0;
                for (int j = 0; j < nn; j++) dsincos_((Br * z->Ri[j] + Bi * z->Rr[j]) * dp, &sa[j], &ca[j]);
            }
        e->i = 0; e->phase = 2;
        /* fall through */
    case 2:
        CHUNKS(m, e->i, length, 1) { x[i] = 0.0; }
        e->k = 0; e->phase = 3;
        /* fall through */
    case 3:
    partial:
        if (e->k == p->npart) { e->phase = 5; goto envelope; }
        {
            const partial *q = &p->pt[e->k];
            double wk = TINE_2PI * (q->ratio * e->f) / 48000.0, ex = dexp(-q->dec / 48000.0);
            phz_init(&e->zb, q->amp * dcos(q->ph0), q->amp * dsin(q->ph0), ex * dcos(wk), ex * dsin(wk));
        }
        e->i = 0; e->phase = 4;
        /* fall through */
    case 4: {                                     /* a partial */
        const partial *q = &p->pt[e->k];
        int plain = q->pm == 0 || !e->pm_on;
        for (int64_t i0; (i0 = e->i) < length; e->i = i0 + 64) {      /* a block of the phasor at a time */
            if (MORE(m, 60)) return 0;
            phz *z = &e->zb; if (i0) phz_adv(z);
            int nn = length - i0 < 64 ? (int)(length - i0) : 64; double Br = z->Br, Bi = z->Bi, *xs = x + i0;
            if (plain) for (int j = 0; j < nn; j++) xs[j] = xs[j] + (Br * z->Ri[j] + Bi * z->Rr[j]);
            else {
                const double *ca = e->ca + i0, *sa = e->sa + i0; double pm = (double)q->pm;
                for (int j = 0; j < nn; j++) {
                    double zr = Br * z->Rr[j] - Bi * z->Ri[j], zi = Br * z->Ri[j] + Bi * z->Rr[j];
                    xs[j] = xs[j] + (zi * ca[j] + pm * (zr * sa[j]));
                }
            }
        }
        e->k++; e->phase = 3;
        goto partial;
    }
    case 5:
    envelope: {
        double dur = (double)e->dq / (16.0 * TINE_S);
        phz_init(&e->za, 1.0, 0.0, dexp(-1.0 / (p->tau * 48000.0)), 0.0);
        phz_init(&e->zb, 1.0, 0.0, dexp(-p->decay / 48000.0), 0.0);
        e->i0 = release_start(dur, (int)length);
        if (e->i0 < length) phz_init(&e->zc, dexp(-p->release * ((double)e->i0 / 48000.0 - dur)), 0.0, dexp(-p->release / 48000.0), 0.0);
        e->g = p->gain * dpow(440.0 / e->f, p->tilt);
        e->fm = p->fade < length ? p->fade : (int)length;
        e->i = 0; e->phase = 6;
    }
        /* fall through */
    case 6:                                       /* its envelope, gain and fade */
        for (int64_t i0; (i0 = e->i) < length; e->i = i0 + 64) {
            if (MORE(m, 280)) return 0;
            phz *za = &e->za, *zb = &e->zb; if (i0) { phz_adv(za); phz_adv(zb); }
            int64_t end = length - i0 < 64 ? length : i0 + 64;
            for (int64_t i = i0; i < end; i++) {
            int j = (int)(i - i0);
            double ar = za->Br * za->Rr[j] - za->Bi * za->Ri[j], dr = zb->Br * zb->Rr[j] - zb->Bi * zb->Ri[j];
            double a = 1.0 - ar; if (p->apow == 2) a = a * a;
            double env = a * dr;
            if (i >= e->i0) { double rr, ri; phz_next(&e->zc, &rr, &ri); env = env * rr; }
            double y = x[i] * env * e->g;
            if (e->fm > 1 && i >= length - e->fm) y = y * (1.0 - (double)(i - (length - e->fm)) / (double)(e->fm - 1));
            x[i] = y;
            }
        }
        c->used = e->mark;
        key[0] = e->pi; key[1] = e->n; key[2] = e->dq; key[3] = length;
        e->i = 0; e->phase = 7;
        break;
    }
    if (e->phase == 7) {                          /* under its tap, into the ring */
        double gv = p->taps[e->tap] * dpow((double)e->v / p->vref, p->vexp) * p->part;
        CHUNKS(m, e->i, length, 2) {
            int64_t o = e->frame + i;
            if (o >= 0 && o < e->L) e->dst[o & (e->W - 1)] = e->dst[o & (e->W - 1)] + x[i] * gv;
        }
        e->phase = 8;
    }
    return 1;
}

/* ---- pieces, streamed a block at a time ----
 * Events come in frame order. Before block k is filtered and convolved, every
 * event that starts before its end is added into two rings (templates' and
 * notes'), each W >= the block + the longest event; a template is made just
 * before its first event. A looped piece's start takes its tail at the end,
 * so out holds the start unfolded until then (tine_ready). */
typedef struct {
    tine_ctx c;
    int stage, sub, which, task;
    int64_t nt, nb, npt;
    int64_t *bands; tpl *tpls; plane (*snap)[P_COUNT]; uint8_t *used; patch *pats;
    uint32_t *made;                          /* each template's number in the order things were made (tk.count), 0 until it is */
    uint8_t *rec; int64_t rl, *hq; double *H; int hn, part; room_job rj;
    plane at[P_COUNT], evpl[P_COUNT];        /* where the piece starts; the events' place while a template is made */
    int64_t frames, L, loop, roll, fi, fo, nev, e, frame, kind, have, i, k, nblk, maxlen, maxsyn, W, hn2, tsum, key;
    double rg, G, hp, hk[5], hz[2];
    double *ds, *da, *head, *blk, *wet, *cache; int64_t ckey[4]; size_t mark;
    tsyn ts; sev se; nev ne; blu bl[8]; int nbl; twid tw;
    int16_t *out; int64_t cap, ready; int kept;
} tine_job;
enum { ST_ROOM, ST_H, ST_CV, ST_SETUP, ST_ZERO, ST_RUN, ST_FIX, ST_DONE };

static int piece_head(tine_ctx *c, tine_job *j)
{
    j->frames = get(c, P_HDR); j->L = get(c, P_HDR); j->loop = get(c, P_HDR); j->roll = get(c, P_HDR);
    j->fi = get(c, P_HDR); j->fo = get(c, P_HDR); j->nev = get(c, P_HDR);
    j->rg = getf64(c); j->G = getf64(c); j->hp = getf64(c);
    BAD(c->bad || !(j->frames > 0 && j->frames <= j->L && j->L <= (int64_t)3600 * TINE_S && j->roll >= 0 && j->roll < j->frames
                    && j->fi >= 0 && j->fo >= 0 && j->fi + j->fo <= j->frames && j->nev >= 0));
    BAD(!(fin(j->rg) && fin(j->G) && j->hp > 0 && j->hp < TINE_S / 2));
    j->frame = 0;
    return 1;
}
/* event e of the piece, read and checked: its length, or 0 */
static int64_t piece_event(tine_ctx *c, tine_job *j, int64_t e, uint8_t *used)
{
    int64_t d = get(c, P_EV), kind = get(c, P_EV);
    j->frame += d;
    BAD(c->bad || (e && d < 0) || j->frame < -(int64_t)3600 * TINE_S || j->frame > j->L);
    if (kind == 0) {
        int64_t key = 0, n = sampled_parse(c, (int)j->nt, &key);
        if (n && used) used[key] = 1;
        return n;
    }
    BAD(kind != 1);
    int64_t pi = get(c, P_SYN), n = get(c, P_SYN), v = get(c, P_SYN), tap = get(c, P_SYN), dq = get(c, P_SYN), length = get(c, P_SYN);
    BAD(c->bad || !(pi >= 0 && pi < j->npt && n >= 0 && n <= 127 && v >= 1 && v <= 127 && tap >= 0 && tap < j->pats[pi].ntaps && length > 0 && length <= 60 * TINE_S && dq >= 0));
    if (length > j->maxsyn) j->maxsyn = length;
    return length;
}

/* a sample of the piece, done: to its place in out */
static void emit(tine_job *j, int64_t src, double v)
{
    int64_t t = src + j->roll; if (t >= j->frames) t -= j->frames;
    double y = v * j->G;
    if (j->fi > 1 && t < j->fi) y = y * ((double)t / (double)(j->fi - 1));
    if (j->fo > 1 && t >= j->frames - j->fo) y = y * (1.0 - (double)(t - (j->frames - j->fo)) / (double)(j->fo - 1));
    double q = y * 32768.0;
    q = (q + 6755399441055744.0) - 6755399441055744.0;      /* round half even */
    if (!(q >= -32767.0)) q = -32767.0;                      /* and NaN */
    if (q > 32767.0) q = 32767.0;
    j->out[t] = (int16_t)q;
}

/* 1 when done, 0 when the step is spent, -1 on an error (in c->bad) */
static int job_run(tine_job *j, meter *m)
{
    tine_ctx *c = &j->c; int64_t W1 = j->W - 1;
    for (;;) switch (j->stage) {
    case ST_ROOM:
        if (j->kept) {                            /* the last piece's room */
            j->hn = tk.hn; j->mark = c->used;
            cv_begin((int)j->hn); j->part = 0; j->stage = ST_CV;
            break;
        }
        if (!j->sub) {
            j->mark = c->used;
            j->hq = tine_alloc(c, sizeof(int64_t) * ROOM_MAX);
            if (c->bad) return -1;
            if (room_begin(&j->rj, j->rec, (int)j->rl, j->hq, ROOM_MAX)) { c->bad = TINE_EBANK; return -1; }
            j->sub = 1;
        }
        {
            int r = room_run(&j->rj, m);
            if (r < 0) { c->bad = TINE_EBANK; return -1; }
            if (!r) return 0;
        }
        j->hn = j->rj.n;
        if (j->hn > CV_PMAX * CV_B) { c->bad = TINE_EBANK; return -1; }
        j->H = tine_alloc(c, sizeof(double) * (size_t)j->hn);
        if (c->bad) return -1;
        j->i = 0; j->stage = ST_H;
        /* fall through */
    case ST_H:
        CHUNKS(m, j->i, j->hn, 3) { j->H[i] = (double)j->hq[i] * (1.0 / 1073741824.0); }
        cv_begin(j->hn); j->part = 0; j->stage = ST_CV;
        /* fall through */
    case ST_CV:                                   /* the room's response, a part at a time */
        for (; j->part < cv_parts; j->part++) {
            if (MORE(m, j->kept ? 9000 : 210000)) return 0;
            if (j->kept) cv_clear(j->part); else cv_part(j->H, (int)j->hn, j->part);
        }
        if (!j->kept) { memcpy(tk.rec, j->rec, (size_t)j->rl); tk.rl = j->rl; tk.hn = j->hn; tk.room = ++tk.count; }
        c->used = j->mark; j->stage = ST_SETUP;
        /* fall through */
    case ST_SETUP: {
        memcpy(c->pl, j->at, sizeof j->at);
        if (!piece_head(c, j)) return -1;
        if (!j->tsum) {}                          /* the templates are kept (tine_keep), placed by start */
        else {
            float *x = tine_alloc(c, sizeof(float) * (size_t)j->tsum);
            if (c->bad) return -1;
            for (int64_t i = 0; i < j->nt; i++) if (j->used[i]) { j->tpls[i].x = x; x += j->tpls[i].n; }
        }
        j->W = 1; while (j->W < CV_B + j->maxlen) j->W *= 2;
        W1 = j->W - 1;
        j->hn2 = j->loop ? (j->frames < j->L - j->frames ? j->frames : j->L - j->frames) : 0;
        j->ds = tine_alloc(c, sizeof(double) * (size_t)j->W); j->da = tine_alloc(c, sizeof(double) * (size_t)j->W);
        j->head = tine_alloc(c, sizeof(double) * (size_t)(j->hn2 ? j->hn2 : 1));
        j->blk = tine_alloc(c, sizeof(double) * CV_B); j->wet = tine_alloc(c, sizeof(double) * CV_B);
        j->cache = tine_alloc(c, sizeof(double) * (size_t)(j->maxsyn ? j->maxsyn : 1));
        if (c->bad) return -1;
        j->tw.n = 0; j->tw.i = 0; j->tw.ready = 0; /* the twiddles, for the longest transform */
        for (int64_t i = 0; i < j->nt; i++) if (j->used[i] && j->tpls[i].kind == 1 && !j->made[i])
            for (int h = 0; h < 2; h++) {
                int N = h ? j->tpls[i].ln : j->tpls[i].hn, M = 1; while (M < 2 * N - 1) M *= 2;
                if (M > j->tw.n) j->tw.n = M;
            }
        if (j->tw.n) {
            j->tw.c = tine_alloc(c, sizeof(double) * (size_t)j->tw.n); j->tw.s = tine_alloc(c, sizeof(double) * (size_t)j->tw.n);
            if (c->bad) return -1;
        }
        j->nbl = 0;                               /* Bluestein's tables for the lengths most templates share, up to 12 MB */
        for (int64_t kept = 0;;) {
            int best = 0, uses = 0;
            for (int64_t i = 0; i < j->nt; i++) if (j->used[i] && j->tpls[i].kind == 1 && !j->made[i])
                for (int h = 0; h < 2; h++) {
                    int N = h ? j->tpls[i].ln : j->tpls[i].hn, u = 0;
                    if (blu_find(j->bl, j->nbl, N)) continue;
                    for (int64_t q = 0; q < j->nt; q++) if (j->used[q] && j->tpls[q].kind == 1 && !j->made[q]) u += (j->tpls[q].hn == N) + (j->tpls[q].ln == N);
                    if (u > uses) { uses = u; best = N; }
                }
            if (uses < 2 || j->nbl == 8) break;
            int N = best, M = 1; while (M < 2 * N - 1) M *= 2;
            int64_t bytes = 8 * (2 * (int64_t)M + 2 * (int64_t)N);
            if (kept + bytes > ((int64_t)12 << 20)) break;
            blu *b = &j->bl[j->nbl++]; b->N = N; b->M = M; b->ready = 0; kept += bytes;
            b->br = tine_alloc(c, sizeof(double) * (size_t)M); b->bi = tine_alloc(c, sizeof(double) * (size_t)M);
            b->qs = tine_alloc(c, sizeof(double) * (size_t)N); b->qc = tine_alloc(c, sizeof(double) * (size_t)N);
            if (c->bad) return -1;
        }
        butter2(j->hp, 1, j->hk); j->hz[0] = j->hz[1] = 0;
        j->nblk = (j->L + CV_B - 1) / CV_B;
        j->i = 0; j->stage = ST_ZERO;
    }
        /* fall through */
    case ST_ZERO:
        CHUNKS(m, j->i, j->W > j->roll ? j->W : j->roll, 5) {
            if (i < j->W) { j->ds[i] = 0.0; j->da[i] = 0.0; }
            if (i < j->roll) j->out[i] = 0;          /* the end's, until it comes */
        }
        j->ready = j->roll;
        j->e = 0; j->k = 0; j->have = 0; j->task = 0; j->sub = 0; j->ckey[0] = -1; j->stage = ST_RUN;
        /* fall through */
    case ST_RUN:
        for (;;) {
            int r = 1;
            if (j->task == 1) {                   /* a template */
                r = tsyn_run(c, m, &j->ts, j->bands, (int)j->nb, (uint64_t)(2 * j->key + 1), j->bl, j->nbl, &j->tw);
                if (r == 1) { j->made[j->key] = ++tk.count; memcpy(c->pl, j->evpl, sizeof j->evpl); j->task = 2; j->se.phase = 0; }
            }
            if (r == 1 && j->task == 2) r = sev_run(c, m, &j->se, j->tpls);
            else if (r == 1 && j->task == 3) r = nev_run(c, m, &j->ne, j->pats, j->cache, j->ckey);
            if (r < 0 || c->bad) return -1;
            if (r == 0) return 0;
            j->task = 0;
            if (j->k == j->nblk) break;
            if (j->sub == 0 && j->e < j->nev) {   /* the next event, if it starts in this block */
                if (!j->have) {
                    if (MORE(m, 7)) return 0;
                    j->frame += get(c, P_EV); j->kind = get(c, P_EV); j->have = 1;
                }
                if (j->frame < (j->k + 1) * CV_B) {
                    j->have = 0; j->e++;
                    if (j->kind == 0) {
                        sev *s = &j->se; s->phase = 0; s->frame = j->frame; s->L = j->L; s->W = j->W; s->dst = j->ds;
                        j->key = get(c, P_KEY); c->pl[P_KEY].i--;
                        j->task = 2;
                        if (!j->made[j->key]) {
                            memcpy(j->evpl, c->pl, sizeof c->pl); memcpy(c->pl, j->snap[j->key], sizeof c->pl);
                            tsyn *z = &j->ts; z->t = &j->tpls[j->key]; z->kind = z->t->kind; z->phase = 0;
                            j->task = 1;
                        }
                    } else {
                        nev *q = &j->ne; q->phase = 0; q->frame = j->frame; q->L = j->L; q->W = j->W; q->dst = j->da;
                        q->pi = get(c, P_SYN); q->n = get(c, P_SYN); q->v = get(c, P_SYN); q->tap = get(c, P_SYN); q->dq = get(c, P_SYN); q->length = get(c, P_SYN);
                        j->task = 3;
                    }
                    continue;
                }
            }
            int64_t t0 = j->k * CV_B;
            switch (j->sub) {
            case 0:                               /* the dry block: templates' high-passed, and notes' */
                if (MORE(m, 10 * CV_B)) return 0;
                for (int i = 0; i < CV_B; i++) {
                    int64_t t = t0 + i, s = t & W1;
                    j->blk[i] = t < j->L ? biquad1(j->hk, j->hz, j->ds[s]) + j->da[s] : 0.0;
                    j->ds[s] = 0.0; j->da[s] = 0.0;
                }
                j->sub = 1;
                /* fall through */
            case 1:
                if (MORE(m, 180000)) return 0;
                cv_in(j->blk); j->part = 0; j->sub = 2;
                /* fall through */
            case 2:
                for (; j->part < cv_parts; j->part++) { if (MORE(m, 5000)) return 0; cv_mac(j->part); }
                j->sub = 3;
                /* fall through */
            case 3:
                if (MORE(m, 165000)) return 0;
                cv_out(j->wet); j->sub = 4;
                /* fall through */
            case 4:                               /* dry + wet, to out or to the start it folds onto */
                if (MORE(m, 7 * CV_B)) return 0;
                for (int i = 0; i < CV_B && t0 + i < j->L; i++) {
                    int64_t t = t0 + i; double v = j->blk[i] + j->wet[i] * j->rg;
                    if (t < j->frames) { if (t < j->hn2) j->head[t] = v; emit(j, t, v); }
                    else if (j->loop) { int64_t h = (t - j->frames) % j->frames; j->head[h] = j->head[h] + v; }
                }
                j->k++; j->sub = 0;
                {
                    int64_t done = j->k * CV_B < j->frames ? j->k * CV_B : j->frames;
                    j->ready = j->roll + done < j->frames ? j->roll + done : j->frames;
                }
            }
        }
        j->i = 0; j->stage = ST_FIX;
        /* fall through */
    case ST_FIX:                                  /* the start, with the tail folded on */
        CHUNKS(m, j->i, j->hn2, 9) { emit(j, i, j->head[i]); }
        j->ready = j->frames; j->stage = ST_DONE;
        /* fall through */
    default:
        return 1;
    }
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
    int64_t *lens = tine_alloc(c, sizeof(int64_t) * (size_t)(npc ? npc : 1));
    if (c->bad) return c->bad;
    for (int64_t k = 0; k < npc; k++) lens[k] = get(c, P_HDR);
    j->bands = tine_alloc(c, sizeof(int64_t) * (size_t)nb);
    j->tpls = tine_alloc(c, sizeof(tpl) * (size_t)(nt ? nt : 1));
    j->snap = tine_alloc(c, sizeof(plane) * P_COUNT * (size_t)(nt ? nt : 1));
    j->used = tine_alloc(c, (size_t)(nt ? nt : 1)); j->made = tine_alloc(c, sizeof(uint32_t) * (size_t)(nt ? nt : 1));
    j->pats = tine_alloc(c, sizeof(patch) * (size_t)(npt ? npt : 1));
    if (c->bad) return c->bad;
    int64_t *bands = j->bands;
    for (int64_t i = 0; i < nb; i++) { bands[i] = get(c, P_HDR); if (!(bands[i] >= 0 && bands[i] <= 1000000 && (i == 0 || bands[i] >= bands[i - 1]))) return TINE_EBANK; }
    for (int64_t i = 0; i < nt; i++) {
        int64_t kind = get(c, P_HDR), rate = get(c, P_HDR), n = get(c, P_HDR);
        if (c->bad || !(rate >= 8000 && rate <= 192000 && n > 0 && n <= 60 * rate)) return c->bad ? c->bad : TINE_EBANK;
        tpl *t = &j->tpls[i]; t->n = (int)n; t->rate = (int)rate; t->a = t->b = 0; t->x = 0; t->kind = (int)kind;
        memcpy(j->snap[i], c->pl, sizeof c->pl); j->used[i] = 0; j->made[i] = 0;
        int ok = kind == 0 ? modal_parse(c, t) : kind == 1 ? looped_parse(c, t, (int)nb) : 0;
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
        memcpy(j->at, c->pl, sizeof j->at);       /* ST_SETUP reads the header again from here */
        if (!piece_head(c, j)) return c->bad;
        if (j->frames != lens[k]) return TINE_EBANK;
        j->maxlen = j->maxsyn = 0;
        for (int64_t e = 0; e < j->nev; e++) {
            int64_t n = piece_event(c, j, e, k == which ? j->used : 0);
            if (!n) return c->bad;
            if (n > j->maxlen) j->maxlen = n;
        }
        if (k != which) continue;
        if (cap < j->frames) return TINE_EMEM;
        j->tsum = 0;
        for (int64_t i = 0; i < nt; i++) if (j->used[i]) j->tsum += j->tpls[i].n;
        {                                         /* every template in the keep, if it holds them, made once for the bank */
            size_t need = (sizeof(uint32_t) * (size_t)nt + 15) & ~(size_t)15;
            uint8_t *k = (uint8_t *)(((uintptr_t)tk.mem + 15) & ~(uintptr_t)15);
            for (int64_t i = 0; i < nt; i++) need += ((size_t)j->tpls[i].n * sizeof(float) + 15) & ~(size_t)15;
            if (tk.mem && need <= tk.size - (size_t)(k - tk.mem)) {
                uint64_t h = 0xcbf29ce484222325ull;
                for (size_t i = 0; i < len; i++) h = (h ^ bank[i]) * 0x100000001b3ull;
                if (h != tk.hash || len != tk.len || nt != tk.nt) { memset(k, 0, sizeof(uint32_t) * (size_t)nt); tk.hash = h; tk.len = len; tk.nt = nt; }
                j->made = (uint32_t *)k;
                size_t at = (sizeof(uint32_t) * (size_t)nt + 15) & ~(size_t)15;
                for (int64_t i = 0; i < nt; i++) { j->tpls[i].x = (float *)(k + at); at += ((size_t)j->tpls[i].n * sizeof(float) + 15) & ~(size_t)15; }
                j->tsum = 0;
            }
        }
        j->kept = tk.rl == rl && !memcmp(tk.rec, j->rec, (size_t)rl);
        if (!j->kept) tk.rl = 0;                  /* the convolution's response will be replaced */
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
    meter m = {0, budget > 0 ? budget : 1};
    int r = job_run(j, &m);
    if (r < 0 || j->c.bad) { if (!j->c.bad) j->c.bad = TINE_EBANK; return j->c.bad; }
    return r;
}

void tine_keep(void *mem, size_t size)
{
    tk.mem = (uint8_t *)mem; tk.size = mem ? size : 0; tk.hash = 0; tk.len = 0; tk.nt = -1; tk.rl = 0;
    tk.count = tk.room = 0;
}

uint32_t tine_kept(void) { return tk.count; }

void tine_keep_first(uint32_t n)
{
    uint32_t *made = (uint32_t *)(((uintptr_t)tk.mem + 15) & ~(uintptr_t)15);
    if (n >= tk.count) return;
    for (int64_t i = 0; i < tk.nt; i++) if (made[i] > n) made[i] = 0;
    if (tk.room > n) tk.rl = 0;
    tk.count = n;
}

int64_t tine_ready(const void *work)
{
    const tine_job *j = job_of((void *)work);
    return j->c.bad ? 0 : j->ready;
}

/* The number of samples of piece `which` written to out, or TINE_EBANK / TINE_EMEM.
 * work: the arena (FORMAT.md, "Memory"). */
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
#include <string.h>
/* tine BANK PIECE OUT.raw: piece as 16-bit little-endian PCM. PIECE may be a
 * list, "2,0,1": each is rendered in turn with the templates kept from the
 * last (tine_keep, TINE_KEEP_MB of it, 64 by default), and the last written. */
int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: tine BANK PIECE[,PIECE...] OUT\n"); return 2; }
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
    const char *km = getenv("TINE_KEEP_MB"), *at = argv[2];
    size_t ks = (size_t)(km ? atol(km) : 64) << 20; void *k = 0;
    if (strchr(at, ',') && (k = malloc(ks))) tine_keep(k, ks);
    for (;;) {
        int which = atoi(at);
        if (w && o && st) {
            r = tine_start(b, (size_t)n, which, o, cap, w, ws);
            int s = 0;
            while (r >= 0 && (s = tine_step(w, atoll(st))) == 0) {}
            if (s < 0) r = s;
        } else if (w && o) r = tine_decode(b, (size_t)n, which, o, cap, w, ws);
        if (r < 0 || !(at = strchr(at, ','))) break;
        at++;
    }
    tine_keep(0, 0); free(k);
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
