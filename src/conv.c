/* Partitioned FFT convolution, as conv.py runs it. */
#include <stdint.h>
#ifdef __clang__
#pragma STDC FP_CONTRACT OFF   /* gcc ignores it: build with -ffp-contract=off, or -std=c11 */
#endif
#define CV_N 8192
#define CV_B (CV_N / 2)
#define CV_H (CV_N / 2 + 1)

static double cv_wc[CV_N], cv_ws[CV_N];          /* by stage: [h + j] for the stage that joins halves of h */
static int cv_rev[CV_N];

static double ssin(double x)
{
    static const double c[6] = {1.0 / 6227020800.0, -1.0 / 39916800.0, 1.0 / 362880.0, -1.0 / 5040.0, 1.0 / 120.0, -1.0 / 6.0};
    double x2 = x * x, p = -1.0 / 1307674368000.0;
    for (int i = 0; i < 6; i++) p = p * x2 + c[i];
    return x * (1.0 + x2 * p);
}
static double scos(double x)
{
    static const double c[8] = {-1.0 / 87178291200.0, 1.0 / 479001600.0, -1.0 / 3628800.0, 1.0 / 40320.0, -1.0 / 720.0, 1.0 / 24.0, -0.5};
    double x2 = x * x, p = 1.0 / 20922789888000.0;
    for (int i = 0; i < 7; i++) p = p * x2 + c[i];
    return 1.0 + x2 * p;
}
static void cv_init(void)
{
    const double step = 6.283185307179586476925286766559 / CV_N;
    for (int k = 0; k < CV_N / 2; k++) {
        int j = k <= CV_N / 4 ? k : CV_N / 2 - k;
        double cc, ss;
        if (j <= CV_N / 8) { cc = scos(j * step); ss = ssin(j * step); }
        else { int m = CV_N / 4 - j; cc = ssin(m * step); ss = scos(m * step); }
        cv_wc[CV_N / 2 + k] = k <= CV_N / 4 ? cc : -cc; cv_ws[CV_N / 2 + k] = ss;
    }
    for (int k = CV_N / 2 - 1; k >= 1; k--) { cv_wc[k] = cv_wc[2 * k]; cv_ws[k] = cv_ws[2 * k]; }
    int bits = 0; while ((1 << bits) < CV_N) bits++;
    for (int i = 0; i < CV_N; i++) {
        int r = 0; for (int b = 0; b < bits; b++) r |= ((i >> b) & 1) << (bits - 1 - b);
        cv_rev[i] = r;
    }
}
static void cv_fft(double *re, double *im, int inverse)
{
    for (int i = 0; i < CV_N; i++) {
        int r = cv_rev[i];
        if (r > i) { double t = re[i]; re[i] = re[r]; re[r] = t; t = im[i]; im[i] = im[r]; im[r] = t; }
    }
    for (int h = 1; h < CV_N; h *= 2) {
        const double *restrict wc = cv_wc + h, *restrict ws = cv_ws + h;
        for (int s = 0; s < CV_N; s += 2 * h) {
            double *restrict xr = re + s, *restrict xi = im + s, *restrict yr = re + s + h, *restrict yi = im + s + h;
            for (int j = 0; j < h; j++) {
                double wr = wc[j], wi = inverse ? ws[j] : -ws[j];
                double br = yr[j], bi = yi[j];
                double tr = wr * br - wi * bi, ti = wr * bi + wi * br;
                double ar = xr[j], ai = xi[j];
                xr[j] = ar + tr; xi[j] = ai + ti;
                yr[j] = ar - tr; yi[j] = ai - ti;
            }
        }
    }
}

#define CV_PMAX 128
static float cv_hr[CV_PMAX][CV_H], cv_hi[CV_PMAX][CV_H], cv_xr[CV_PMAX][CV_H], cv_xi[CV_PMAX][CV_H];
static double cv_re[CV_N], cv_im[CV_N], cv_tail[CV_B];
static int cv_parts, cv_p;

/* h: n impulse-response values (exact in double), a part at a time:
   cv_begin, then cv_part for each part. cv_begin returns the parts, or -1 if too many. */
static int cv_begin(int n)
{
    cv_init();
    cv_parts = (n + CV_B - 1) / CV_B;
    if (cv_parts > CV_PMAX) return -1;
    for (int i = 0; i < CV_B; i++) cv_tail[i] = 0;
    cv_p = 0;
    return cv_parts;
}
/* part p of the input's history cleared, the response kept: a piece with the room the last one had */
static void cv_clear(int p)
{
    for (int k = 0; k < CV_H; k++) cv_xr[p][k] = cv_xi[p][k] = 0;
}
static void cv_part(const double *h, int n, int p)
{
    for (int i = 0; i < CV_N; i++) { cv_re[i] = (i < CV_B && p * CV_B + i < n) ? h[p * CV_B + i] : 0; cv_im[i] = 0; }
    cv_fft(cv_re, cv_im, 0);
    for (int k = 0; k < CV_H; k++) { cv_hr[p][k] = (float)(cv_re[k] * (1.0 / CV_N)); cv_hi[p][k] = (float)(cv_im[k] * (1.0 / CV_N)); cv_xr[p][k] = cv_xi[p][k] = 0; }
}
/* A block of x convolved: cv_in, then cv_mac for each part q, then cv_out. */
static double cv_yr[CV_H], cv_yi[CV_H];
static void cv_in(const double *x)
{
    for (int i = 0; i < CV_N; i++) { cv_re[i] = i < CV_B ? x[i] : 0; cv_im[i] = 0; }
    cv_fft(cv_re, cv_im, 0);
    cv_p = (cv_p + cv_parts - 1) % cv_parts;
    for (int k = 0; k < CV_H; k++) { cv_xr[cv_p][k] = (float)cv_re[k]; cv_xi[cv_p][k] = (float)cv_im[k]; cv_yr[k] = cv_yi[k] = 0; }
}
static void cv_mac(int q)
{
    const float *restrict xr = cv_xr[(cv_p + q) % cv_parts], *restrict xi = cv_xi[(cv_p + q) % cv_parts], *restrict hr = cv_hr[q], *restrict hi = cv_hi[q];
    double *restrict yr = cv_yr, *restrict yi = cv_yi;
    for (int k = 0; k < CV_H; k++) {
        double a = xr[k], b = xi[k], c = hr[k], d = hi[k];
        yr[k] = yr[k] + (a * c - b * d);
        yi[k] = yi[k] + (a * d + b * c);
    }
}
static void cv_out(double *out)
{
    for (int k = 0; k < CV_H; k++) { cv_re[k] = cv_yr[k]; cv_im[k] = cv_yi[k]; }
    for (int k = 1; k < CV_N / 2; k++) { cv_re[CV_N - k] = cv_yr[k]; cv_im[CV_N - k] = -cv_yi[k]; }
    cv_fft(cv_re, cv_im, 1);
    for (int i = 0; i < CV_B; i++) { out[i] = cv_re[i] + cv_tail[i]; cv_tail[i] = cv_re[CV_B + i]; }
}
#ifdef CONV_MAIN
static int cv_load(const double *h, int n)
{
    if (cv_begin(n) < 0) return -1;
    for (int p = 0; p < cv_parts; p++) cv_part(h, n, p);
    return 0;
}
static void cv_block(const double *x, double *out)
{
    cv_in(x);
    for (int q = 0; q < cv_parts; q++) cv_mac(q);
    cv_out(out);
}

#include <stdio.h>
int main(int argc, char **argv)
{
    static double h[CV_PMAX * CV_B], x[CV_B], y[CV_B];
    FILE *f = fopen(argv[1], "rb"); int n = (int)fread(h, 8, CV_PMAX * CV_B, f); fclose(f);
    if (cv_load(h, n)) return 1;
    f = fopen(argv[2], "rb"); FILE *o = fopen(argv[3], "wb");
    while (fread(x, 8, CV_B, f) == CV_B) { cv_block(x, y); fwrite(y, 8, CV_B, o); }
    fclose(f); fclose(o); return 0;
}
#endif
