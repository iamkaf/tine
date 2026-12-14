"""Double-precision exp, log, log1p and sqrt from IEEE +, -, *, / alone, so the
C decoder's own copies (dmath in play.c) give the same bits. Scalar and numpy."""
import math
import numpy as np

LN2_HI = 6.93147180369123816490e-01
LN2_LO = 1.90821492927058770002e-10
INV_LN2 = 1.44269504088896338700e+00
# exp(r), |r| <= ln2/2: Taylor to r^13 / 13!
EXP_C = [1.0 / math.factorial(i) for i in range(14)]

EXP_MIN = -708.0     # below this (or NaN) the result is 0: it would not be normal
EXP_MAX = 709.0      # above, saturate

def exp(x):
    if not (x >= EXP_MIN): return 0.0
    if x > EXP_MAX: x = EXP_MAX
    k = int(x * INV_LN2 + (0.5 if x >= 0 else -0.5))
    r = (x - k * LN2_HI) - k * LN2_LO
    p = EXP_C[13]
    for c in reversed(EXP_C[:13]):
        p = p * r + c
    return math.ldexp(p, k)

def exp_v(x):
    x0 = np.asarray(x, np.float64); low = ~(x0 >= EXP_MIN)
    x = np.where(low, 0.0, np.minimum(x0, EXP_MAX))
    k = np.trunc(x * INV_LN2 + np.where(x >= 0, 0.5, -0.5))
    r = (x - k * LN2_HI) - k * LN2_LO
    p = np.full_like(r, EXP_C[13])
    for c in reversed(EXP_C[:13]):
        p = p * r + c
    return np.where(low, 0.0, np.ldexp(p, k.astype(np.int64)))

SQRT_HALF = 0.70710678118654752440
NORMAL_MIN = 2.2250738585072014e-308
NORMAL_MAX = 1.7976931348623157e308

def log(x):
    """0 unless x is normal and positive."""
    if not (NORMAL_MIN <= x <= NORMAL_MAX): return 0.0
    m, e = math.frexp(x)            # x = m 2^e, m in [0.5, 1)
    if m < SQRT_HALF:
        m = m * 2.0; e -= 1
    s = (m - 1.0) / (m + 1.0); s2 = s * s
    p = 1.0 / 29.0
    for j in range(27, 0, -2):
        p = p * s2 + 1.0 / j
    return 2.0 * s * p + e * LN2_HI + e * LN2_LO

def log1p(y):
    u = 1.0 + y
    if u == 1.0:
        return y
    return log(u) + (y - (u - 1.0)) / u

def sqrt(x):
    """Newton from a halved exponent, a fixed number of steps; 0 unless x is normal and positive."""
    if not (NORMAL_MIN <= x <= NORMAL_MAX): return 0.0
    m, e = math.frexp(x)
    y = math.ldexp(0.75, (e + 1) // 2)
    for _ in range(8):
        y = 0.5 * (y + x / y)
    return y
