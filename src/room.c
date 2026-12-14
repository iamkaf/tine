/* The hall: a mono impulse response from a room record, as room.py builds it. */
#include <stddef.h>
#include <stdint.h>
/* The only C library functions the decoder calls; a freestanding build supplies them. */
void *memcpy(void *restrict d, const void *restrict s, size_t n);
void *memmove(void *d, const void *s, size_t n);
void *memset(void *d, int c, size_t n);
int memcmp(const void *a, const void *b, size_t n);
#ifdef __clang__
#pragma STDC FP_CONTRACT OFF   /* gcc ignores it: build with -ffp-contract=off, or -std=c11 */
#endif

/* ---- double math from +, -, *, / (dmath.py) ---- */
static double ldexp_(double m, int e)        /* m normal, result normal */
{
    uint64_t b; memcpy(&b, &m, 8);
    b += (uint64_t)(int64_t)e << 52;
    memcpy(&m, &b, 8); return m;
}
static double frexp_(double x, int *e)       /* x > 0 normal: x = m 2^e, m in [0.5, 1) */
{
    uint64_t b; memcpy(&b, &x, 8);
    *e = (int)((b >> 52) & 0x7ff) - 1022;
    b = (b & 0x800fffffffffffffull) | (1022ull << 52);
    memcpy(&x, &b, 8); return x;
}
static double dexp(double x)
{
    static const double c[14] = {1.0, 1.0, 0.5, 1.0/6, 1.0/24, 1.0/120, 1.0/720, 1.0/5040,
        1.0/40320, 1.0/362880, 1.0/3628800, 1.0/39916800, 1.0/479001600, 1.0/6227020800.0};
    if (!(x >= -708.0)) return 0.0;          /* below: not normal (and NaN): 0 */
    if (x > 709.0) x = 709.0;                /* above: saturate */
    int64_t k = (int64_t)(x * 1.44269504088896338700e+00 + (x >= 0 ? 0.5 : -0.5));
    double r = (x - (double)k * 6.93147180369123816490e-01) - (double)k * 1.90821492927058770002e-10;
    double p = c[13];
    for (int i = 12; i >= 0; i--) p = p * r + c[i];
    return ldexp_(p, (int)k);
}
static double dlog(double x)                 /* 0 unless x is normal and positive */
{
    if (!(x >= 2.2250738585072014e-308 && x <= 1.7976931348623157e308)) return 0.0;
    int e; double m = frexp_(x, &e);
    if (m < 0.70710678118654752440) { m = m * 2.0; e -= 1; }
    double s = (m - 1.0) / (m + 1.0), s2 = s * s, p = 1.0 / 29.0;
    for (int j = 27; j > 0; j -= 2) p = p * s2 + 1.0 / j;
    return 2.0 * s * p + e * 6.93147180369123816490e-01 + e * 1.90821492927058770002e-10;
}
static double dlog1p(double y)
{
    double u = 1.0 + y;
    if (u == 1.0) return y;
    return dlog(u) + (y - (u - 1.0)) / u;
}
static double dsqrt(double x)                /* 0 unless x is normal and positive */
{
    if (!(x >= 2.2250738585072014e-308 && x <= 1.7976931348623157e308)) return 0.0;
    int e; frexp_(x, &e);
    double y = ldexp_(0.75, (e + 1) >> 1);
    for (int i = 0; i < 8; i++) y = 0.5 * (y + x / y);
    return y;
}

/* ---- PCG64 (XSL-RR 128/64), as numpy's ---- */
typedef struct { uint64_t hi, lo; } u128;
static uint64_t mulhi64(uint64_t a, uint64_t b)
{
    uint64_t a0 = (uint32_t)a, a1 = a >> 32, b0 = (uint32_t)b, b1 = b >> 32;
    uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    uint64_t mid = (p00 >> 32) + (uint32_t)p01 + (uint32_t)p10;
    return p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}
typedef struct { u128 s, inc; } pcg64;
static uint64_t pcg_next(pcg64 *g)
{
    const uint64_t mh = 0x2360ED051FC65DA4ull, ml = 0x4385DF649FCCF645ull;
    u128 s = g->s, r;
    r.lo = s.lo * ml;
    r.hi = mulhi64(s.lo, ml) + s.lo * mh + s.hi * ml;
    r.lo += g->inc.lo; r.hi += g->inc.hi + (r.lo < g->inc.lo);
    g->s = r;
    uint64_t x = r.hi ^ r.lo; unsigned rot = (unsigned)(r.hi >> 58);
    return (x >> rot) | (x << ((64 - rot) & 63));
}
static double pcg_double(pcg64 *g) { return (double)(pcg_next(g) >> 11) * (1.0 / 9007199254740992.0); }

static uint64_t zk[256]; static double zw[256], zf[256];
static void zig_tables(void)
{
    double m1 = 4503599627370496.0, dn = 3.6541528853610088, tn = dn, vn = 4.92867323399e-3;
    double q = vn / dexp(-.5 * dn * dn);
    zk[0] = (uint64_t)((dn / q) * m1); zk[1] = 0;
    zw[0] = q / m1; zw[255] = dn / m1;
    zf[0] = 1.0; zf[255] = dexp(-.5 * dn * dn);
    for (int i = 254; i >= 1; i--) {
        dn = dsqrt(-2. * dlog(vn / dn + dexp(-.5 * dn * dn)));
        zk[i + 1] = (uint64_t)((dn / tn) * m1); tn = dn;
        zf[i] = dexp(-.5 * dn * dn); zw[i] = dn / m1;
    }
}
static double normal(pcg64 *g)
{
    const double R = 3.6541528853610087963519472518, INV_R = 0.27366123732975827203338247596;
    for (;;) {
        uint64_t r = pcg_next(g); int idx = (int)(r & 0xff); r >>= 8;
        int sign = (int)(r & 1); uint64_t rabs = (r >> 1) & 0x000fffffffffffffull;
        double x = (double)rabs * zw[idx];
        if (sign) x = -x;
        if (rabs < zk[idx]) return x;
        if (idx == 0) {
            for (;;) {
                double xx = -INV_R * dlog1p(-pcg_double(g)), yy = -dlog1p(-pcg_double(g));
                if (yy + yy > xx * xx) return ((rabs >> 8) & 1) ? -(R + xx) : R + xx;
            }
        }
        if ((zf[idx - 1] - zf[idx]) * pcg_double(g) + zf[idx] < dexp(-.5 * x * x)) return x;
    }
}

/* biquads in series, float32, transposed direct form II: each sample through each section in turn */
static void sosfilt32(const float (*sos)[6], int nsec, float *x, int n)
{
    float z[8][2] = {{0}};
    for (int i = 0; i < n; i++) {
        float c = x[i];
        for (int s = 0; s < nsec; s++) {
            float y = sos[s][0] * c + z[s][0];
            z[s][0] = sos[s][1] * c - sos[s][4] * y + z[s][1];
            z[s][1] = sos[s][2] * c - sos[s][5] * y;
            c = y;
        }
        x[i] = c;
    }
}

/* ---- the record, little-endian (FORMAT.md, "Room") ---- */
typedef struct { const uint8_t *p, *end; int bad; } rd;
static uint64_t rd_u(rd *r, int n)
{
    uint64_t v = 0;
    if (r->end - r->p < n) { r->bad = 1; return 0; }
    for (int i = 0; i < n; i++) v |= (uint64_t)r->p[i] << (8 * i);
    r->p += n; return v;
}
static double rd_f64(rd *r) { uint64_t b = rd_u(r, 8); double d; memcpy(&d, &b, 8); return d; }
static float rd_f32(rd *r) { uint32_t b = (uint32_t)rd_u(r, 4); float f; memcpy(&f, &b, 4); return f; }

#define ROOM_MAX (48000 * 8)
static float rm_noise[ROOM_MAX], rm_ir[ROOM_MAX];
static double rm_h[ROOM_MAX];

/* ---- work a step at a time (tine.c's loops use it too) ----
 * Each loop that takes long keeps its place in a struct and stops when the
 * step's budget is spent, to go on at the next call. A unit is roughly a
 * nanosecond's work here. */
typedef struct { int64_t spent, budget; } meter;
#define MORE(m, cost) ((m)->spent >= (m)->budget ? 1 : ((m)->spent += (cost), 0))

/* Builds the impulse response into out (n of them), a step at a time. */
typedef struct {
    rd r, t; const uint8_t *taps, *bands; int64_t *out;
    int n, ntaps, ns, nb, bs, ch, k, b, i, phase;
    pcg64 g; double predelay, fade, gain, lo, hi, rt, a, dot, sc; float sos[8][6], z[8][2];
} room_job;
static float rm_lp[1024];
/* the record read: 0, or -1 if it is not one */
static int room_begin(room_job *j, const uint8_t *rec, int len, int64_t *out, int cap)
{
    rd r = {rec, rec + len, 0};
    j->n = (int)rd_u(&r, 4); j->out = out;
    j->g.s.hi = rd_u(&r, 8); j->g.s.lo = rd_u(&r, 8); j->g.inc.hi = rd_u(&r, 8); j->g.inc.lo = rd_u(&r, 8);
    j->predelay = rd_f64(&r); j->fade = rd_f64(&r); j->gain = rd_f64(&r);
    if (r.bad || j->n < 1 || j->n > ROOM_MAX || j->n > cap) return -1;
    if (!(j->predelay >= 0 && j->predelay <= 1 && j->fade > 0 && j->fade <= 1 && j->gain >= -1e6 && j->gain <= 1e6)) return -1;
    j->ntaps = (int)rd_u(&r, 1);
    j->taps = r.p; r.p += 17 * j->ntaps;
    if (r.p > r.end) return -1;
    j->ns = (int)rd_u(&r, 1);
    if (j->ns < 1 || j->ns > 8) return -1;
    for (int s = 0; s < j->ns; s++) { j->sos[s][0] = rd_f32(&r); j->sos[s][1] = rd_f32(&r); j->sos[s][2] = rd_f32(&r); j->sos[s][3] = 1; j->sos[s][4] = rd_f32(&r); j->sos[s][5] = rd_f32(&r); }
    if (r.bad) return -1;
    j->bands = r.p; j->r = r;
    j->phase = 0;
    return 0;
}
/* 1 when out holds the response, 0 for more, -1 if the record is not one */
static int room_run(room_job *j, meter *m)
{
    int n = j->n;
    switch (j->phase) {
    case 0:
        zig_tables();
        memset(rm_lp, 0, sizeof rm_lp); rm_lp[0] = 1.0f;
        sosfilt32((const float (*)[6])j->sos, j->ns, rm_lp, 1024);
        j->i = 0; j->phase = 1;
        /* fall through */
    case 1:
        for (; j->i < n; j->i++) { if (MORE(m, 1)) return 0; rm_h[j->i] = 0; }
        j->ch = 0; j->phase = 2;
        /* fall through */
    case 2:
    channel:
        if (j->ch == 2) { j->i = 0; j->phase = 9; goto out; }
        { rd t = {j->taps, j->taps + 17 * j->ntaps, 0}; j->t = t; }
        j->k = 0; j->phase = 3;
        /* fall through */
    case 3:                                       /* taps of the low-passed impulse */
        for (; j->k < j->ntaps; j->k++) {
            if (MORE(m, 2048)) return 0;
            double ms = rd_f64(&j->t), tg = rd_f64(&j->t); int sign = (int8_t)rd_u(&j->t, 1);
            if (!(ms >= 0 && ms <= 10000 && tg >= -1e3 && tg <= 1e3)) return -1;
            double jitter = -3.0 + 6.0 * pcg_double(&j->g);
            int64_t off = (int64_t)(48000 * (ms + jitter) * 0.001);
            if (off < 0 || off >= n) return -1;
            double w = 0.5 * tg * sign;
            for (int q = 0; q < 1024 && off + q < n; q++) rm_h[off + q] += w * (double)rm_lp[q];
        }
        j->i = 0; j->phase = 4;
        /* fall through */
    case 4:
        for (; j->i < n; j->i++) { if (MORE(m, 1)) return 0; rm_ir[j->i] = 0; }
        j->r.p = j->bands;
        j->nb = (int)rd_u(&j->r, 1); j->b = 0;
        j->phase = 5;
        /* fall through */
    case 5:
    band:
        if (j->b == j->nb) { j->i = 0; j->phase = 8; goto sum; }
        j->lo = rd_f64(&j->r); j->hi = rd_f64(&j->r); j->rt = rd_f64(&j->r); j->a = rd_f64(&j->r);
        j->bs = (int)rd_u(&j->r, 1);
        if (j->bs < 1 || j->bs > 8) return -1;
        for (int s = 0; s < j->bs; s++) { j->sos[s][0] = rd_f32(&j->r); j->sos[s][1] = rd_f32(&j->r); j->sos[s][2] = rd_f32(&j->r); j->sos[s][3] = 1; j->sos[s][4] = rd_f32(&j->r); j->sos[s][5] = rd_f32(&j->r); }
        if (j->r.bad || !(j->lo >= 0 && j->lo < j->hi && j->hi <= 24000 && j->rt > 0 && j->rt <= 100 && j->a >= -1e3 && j->a <= 1e3)) return -1;
        for (int s = 0; s < 8; s++) j->z[s][0] = j->z[s][1] = 0;
        j->i = 0; j->phase = 6;
        /* fall through */
    case 6:                                       /* Gaussian noise through the band's filter */
        for (; j->i < n; j->i++) {
            if (MORE(m, 30 + 12 * j->bs)) return 0;
            float c = (float)normal(&j->g);
            for (int s = 0; s < j->bs; s++) {
                float y = j->sos[s][0] * c + j->z[s][0];
                j->z[s][0] = j->sos[s][1] * c - j->sos[s][4] * y + j->z[s][1];
                j->z[s][1] = j->sos[s][2] * c - j->sos[s][5] * y;
                c = y;
            }
            rm_noise[j->i] = c;
        }
        j->dot = 0; j->i = 0; j->phase = 7;
        /* fall through */
    case 7:
        for (; j->i < n; j->i++) {
            if (MORE(m, 40)) return 0;
            int i = j->i;
            double t = (double)i / 48000.0 - j->predelay, ramp = t / j->fade;
            ramp = ramp < 0 ? 0 : ramp > 1 ? 1 : ramp;
            double u = (double)rm_noise[i] * dexp(-6.91 * t / j->rt) * ramp;
            j->dot += u * u;
        }
        if (!(j->dot > 0 && j->dot <= 1.7976931348623157e308)) return -1;
        j->sc = dsqrt((j->hi - j->lo) / (48000 / 2) / j->dot);
        j->i = 0; j->phase = 70;
        /* fall through */
    case 70:
        for (; j->i < n; j->i++) {
            if (MORE(m, 40)) return 0;
            int i = j->i;
            double t = (double)i / 48000.0 - j->predelay, ramp = t / j->fade;
            ramp = ramp < 0 ? 0 : ramp > 1 ? 1 : ramp;
            double u = (double)rm_noise[i] * dexp(-6.91 * t / j->rt) * ramp;
            rm_ir[i] = (float)((double)rm_ir[i] + u * j->a * j->sc);
        }
        j->b++; j->phase = 5;
        goto band;
    case 8:
    sum:
        for (; j->i < n; j->i++) { if (MORE(m, 2)) return 0; rm_h[j->i] += 0.5 * (double)rm_ir[j->i]; }
        j->ch++; j->phase = 2;
        goto channel;
    case 9:
    out:
        for (; j->i < n; j->i++) {
            if (MORE(m, 4)) return 0;
            double v = rm_h[j->i] * (j->gain * 1073741824.0) + 0.5;
            if (!(v > -4.6e18)) v = v != v ? 0.0 : -4.6e18;     /* clamp, NaN to 0 */
            if (v > 4.6e18) v = 4.6e18;
            int64_t q = (int64_t)v; if ((double)q > v) q--;      /* floor */
            j->out[j->i] = q;
        }
        j->phase = 10;
        /* fall through */
    default:
        return 1;
    }
}
/* Builds the impulse response into out (n of them); returns n, or -1. */
int room_build(const uint8_t *rec, int len, int64_t *out, int cap)
{
    static room_job j; meter m = {0, INT64_MAX};
    if (room_begin(&j, rec, len, out, cap)) return -1;
    return room_run(&j, &m) == 1 ? j.n : -1;
}

#ifdef ROOM_MAIN
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv)
{
    FILE *f = fopen(argv[1], "rb"); static uint8_t rec[65536]; int len = (int)fread(rec, 1, sizeof rec, f); fclose(f);
    static int64_t ir[ROOM_MAX];
    int n = room_build(rec, len, ir, ROOM_MAX);
    if (n < 0) { fprintf(stderr, "bad room\n"); return 1; }
    f = fopen(argv[2], "wb"); fwrite(ir, 8, (size_t)n, f); fclose(f);
    return 0;
}
#endif
