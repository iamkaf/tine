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

/* Builds the impulse response into out (n of them); returns n, or -1. */
int room_build(const uint8_t *rec, int len, int64_t *out, int cap)
{
    rd r = {rec, rec + len, 0};
    int n = (int)rd_u(&r, 4);
    pcg64 g; g.s.hi = rd_u(&r, 8); g.s.lo = rd_u(&r, 8); g.inc.hi = rd_u(&r, 8); g.inc.lo = rd_u(&r, 8);
    double predelay = rd_f64(&r), fade = rd_f64(&r), gain = rd_f64(&r);
    if (r.bad || n < 1 || n > ROOM_MAX || n > cap) return -1;
    if (!(predelay >= 0 && predelay <= 1 && fade > 0 && fade <= 1 && gain >= -1e6 && gain <= 1e6)) return -1;
    zig_tables();
    static float lp[1024]; float sos[8][6];                  /* static: a core's stack is small */
    memset(lp, 0, sizeof lp); lp[0] = 1.0f;
    int ntaps = (int)rd_u(&r, 1);
    const uint8_t *taps = r.p; r.p += 17 * ntaps;
    if (r.p > r.end) return -1;
    int ns = (int)rd_u(&r, 1);
    if (ns < 1 || ns > 8) return -1;
    for (int s = 0; s < ns; s++) { sos[s][0] = rd_f32(&r); sos[s][1] = rd_f32(&r); sos[s][2] = rd_f32(&r); sos[s][3] = 1; sos[s][4] = rd_f32(&r); sos[s][5] = rd_f32(&r); }
    if (r.bad) return -1;
    sosfilt32((const float (*)[6])sos, ns, lp, 1024);
    const uint8_t *bands = r.p;
    for (int i = 0; i < n; i++) rm_h[i] = 0;
    for (int c = 0; c < 2; c++) {
        rd t = {taps, taps + 17 * ntaps, 0};
        for (int k = 0; k < ntaps; k++) {
            double ms = rd_f64(&t), tg = rd_f64(&t); int sign = (int8_t)rd_u(&t, 1);
            if (!(ms >= 0 && ms <= 10000 && tg >= -1e3 && tg <= 1e3)) return -1;
            double jitter = -3.0 + 6.0 * pcg_double(&g);
            int64_t off = (int64_t)(48000 * (ms + jitter) * 0.001);
            if (off < 0 || off >= n) return -1;
            double w = 0.5 * tg * sign;
            for (int j = 0; j < 1024 && off + j < n; j++) rm_h[off + j] += w * (double)lp[j];
        }
        for (int i = 0; i < n; i++) rm_ir[i] = 0;
        r.p = bands;
        int nb = (int)rd_u(&r, 1);
        for (int b = 0; b < nb; b++) {
            double lo = rd_f64(&r), hi = rd_f64(&r), rt = rd_f64(&r), a = rd_f64(&r);
            int bs = (int)rd_u(&r, 1);
            if (bs < 1 || bs > 8) return -1;
            for (int s = 0; s < bs; s++) { sos[s][0] = rd_f32(&r); sos[s][1] = rd_f32(&r); sos[s][2] = rd_f32(&r); sos[s][3] = 1; sos[s][4] = rd_f32(&r); sos[s][5] = rd_f32(&r); }
            if (r.bad || !(lo >= 0 && lo < hi && hi <= 24000 && rt > 0 && rt <= 100 && a >= -1e3 && a <= 1e3)) return -1;
            for (int i = 0; i < n; i++) rm_noise[i] = (float)normal(&g);
            sosfilt32((const float (*)[6])sos, bs, rm_noise, n);
            double dot = 0;
            for (int i = 0; i < n; i++) {
                double t = (double)i / 48000.0 - predelay, ramp = t / fade;
                ramp = ramp < 0 ? 0 : ramp > 1 ? 1 : ramp;
                double u = (double)rm_noise[i] * dexp(-6.91 * t / rt) * ramp;
                dot += u * u;
            }
            if (!(dot > 0 && dot <= 1.7976931348623157e308)) return -1;
            double sc = dsqrt((hi - lo) / (48000 / 2) / dot);
            for (int i = 0; i < n; i++) {
                double t = (double)i / 48000.0 - predelay, ramp = t / fade;
                ramp = ramp < 0 ? 0 : ramp > 1 ? 1 : ramp;
                double u = (double)rm_noise[i] * dexp(-6.91 * t / rt) * ramp;
                rm_ir[i] = (float)((double)rm_ir[i] + u * a * sc);
            }
        }
        for (int i = 0; i < n; i++) rm_h[i] += 0.5 * (double)rm_ir[i];
    }
    double scale = gain * 1073741824.0;
    for (int i = 0; i < n; i++) {
        double v = rm_h[i] * scale + 0.5;
        if (!(v > -4.6e18)) v = v != v ? 0.0 : -4.6e18;     /* clamp, NaN to 0 */
        if (v > 4.6e18) v = 4.6e18;
        int64_t q = (int64_t)v; if ((double)q > v) q--;      /* floor */
        out[i] = q;
    }
    return n;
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
