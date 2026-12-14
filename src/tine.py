"""Reference decoder: a bank in, each piece's 16-bit PCM out. Every operation is
IEEE double +, -, *, / (or floor, ldexp, compare) in the order the C decoder
runs it, vectorised only across elements that C computes independently, so
both give the same bits. FORMAT.md describes the bank."""
import struct
import numpy as np
import dmath, room, conv

S = 48000
PI = 3.141592653589793
TWO_PI = 6.283185307179586
TWO_OVER_PI = 0.6366197723675814
PIO2_HI = 1.5707963267341256      # pi/2 split so k * PIO2_HI is exact for k < 2**20
PIO2_LO = 6.077100506506192e-11
LN10_20 = 0.11512925464970229     # ln(10) / 20
LN2_1200 = 0.0005776226504666211  # ln(2) / 1200
LN2_12 = 0.057762265046662105     # ln(2) / 12
SQRT2 = 1.4142135623730951

PLANES = ["hdr", "f64", "room", "att", "k", "J", "decay", "dfreq", "mdb", "mph",
          "bin", "ldb", "lph", "nb", "ne", "ev", "key", "rate", "pos0", "pc.dt", "pc.c",
          "tone", "g.n", "g.dt", "g.db", "syn"]
MAGIC = b"TINE"

class BadBank(Exception):
    pass

def finite(x): return x == x and x - x == 0.0

# ---- the planes ----
class Reader:
    def __init__(self, data):
        if data[:4] != MAGIC or len(data) < 5: raise BadBank("magic")
        n = data[4]; p = 5
        if n != len(PLANES): raise BadBank("planes")
        self.v = {}; self.i = {}
        for name in PLANES:
            if p + 5 > len(data): raise BadBank("truncated")
            w = data[p]; cnt = struct.unpack_from("<I", data, p + 1)[0]; p += 5
            if w not in (1, 2, 4, 8) or p + w * cnt > len(data): raise BadBank("plane")
            if (w == 8) != (name == "f64") and cnt: raise BadBank("plane width")
            self.v[name] = np.frombuffer(data, {1: "<i1", 2: "<i2", 4: "<i4", 8: "<i8"}[w], cnt, p).astype(np.int64)
            self.i[name] = 0; p += w * cnt
    def get(self, name, n=None):
        k = 1 if n is None else n
        a = self.i[name]
        if k < 0 or a + k > len(self.v[name]): raise BadBank("short " + name)
        self.i[name] = a + k
        return int(self.v[name][a]) if n is None else self.v[name][a:a + k]
    def f64(self):
        return float(np.int64(self.get("f64")).view(np.float64))
    def f32(self, name):
        return float(np.int32(self.get(name)).view(np.float32))

def cum(a):
    """Running sum of integer deltas."""
    return np.cumsum(a, dtype=np.int64)

# ---- trigonometry: any finite angle ----
def sincos(theta):
    theta = np.asarray(theta, np.float64)
    theta = np.where((theta > -1e15) & (theta < 1e15), theta, 0.0)
    k = np.floor(theta * TWO_OVER_PI + 0.5)
    r = (theta - k * PIO2_HI) - k * PIO2_LO
    q = (k.astype(np.int64)) & 3
    s0 = conv._sin(r); c0 = conv._cos(r)
    s = np.where(q == 0, s0, np.where(q == 1, c0, np.where(q == 2, -s0, -c0)))
    c = np.where(q == 0, c0, np.where(q == 1, -s0, np.where(q == 2, -c0, s0)))
    return s, c

def sin1(x): return float(sincos(np.array([x]))[0][0])
def cos1(x): return float(sincos(np.array([x]))[1][0])
def exp1(x): return dmath.exp(x)
def pow1(a, b): return dmath.exp(b * dmath.log(a))

def interp(t, xp, fp):
    """Piecewise linear through (xp, fp), held flat outside; xp increasing ints."""
    t = np.asarray(t, np.float64); xp = np.asarray(xp, np.float64); fp = np.asarray(fp, np.float64)
    j = np.clip(np.searchsorted(xp, t, side="right") - 1, 0, len(xp) - 2) if len(xp) > 1 else np.zeros(len(t), int)
    if len(xp) == 1: return np.full(len(t), fp[0])
    x0 = xp[j]; x1 = xp[j + 1]; f0 = fp[j]; f1 = fp[j + 1]
    y = f0 + (t - x0) * ((f1 - f0) / (x1 - x0))
    y = np.where(t <= xp[0], fp[0], y)
    return np.where(t >= xp[-1], fp[-1], y)

# ---- FFT of any power of two, and Bluestein for any length ----
_tw = {}
def _twiddles(n):
    if n not in _tw:
        c, s = conv.twiddles(n)
        bits = n.bit_length() - 1
        rev = np.zeros(n, np.int64)
        for b in range(bits):
            rev |= ((np.arange(n) >> b) & 1) << (bits - 1 - b)
        _tw[n] = (c, s, rev)
    return _tw[n]

def fft(re, im, inverse=False):
    n = len(re); WC, WS, REV = _twiddles(n)
    re = re[REV].copy(); im = im[REV].copy(); size = 2
    while size <= n:
        h = size // 2; step = n // size
        wr = WC[::step][:h]; wi = (WS[::step][:h] if inverse else -WS[::step][:h])
        r = re.reshape(-1, size); i = im.reshape(-1, size)
        br, bi = r[:, h:].copy(), i[:, h:].copy()
        tr = wr * br - wi * bi; ti = wr * bi + wi * br
        ar, ai = r[:, :h].copy(), i[:, :h].copy()
        r[:, :h] = ar + tr; i[:, :h] = ai + ti
        r[:, h:] = ar - tr; i[:, h:] = ai - ti
        size *= 2
    return re, im

def idft(zr, zi):
    """sum_k z_k e^{+2 pi i k t / N}, t < N, any N (Bluestein): its real and imaginary parts."""
    n = len(zr); M = 1
    while M < 2 * n - 1: M *= 2
    m = np.arange(n, dtype=np.int64)
    th = ((m * m) % (2 * n)).astype(np.float64) * (PI / n)
    ws, wc = sincos(th)                                  # w_m = e^{+i pi m^2 / N}
    ar = np.zeros(M); ai = np.zeros(M)
    ar[:n] = zr * wc - zi * ws; ai[:n] = zr * ws + zi * wc
    br = np.zeros(M); bi = np.zeros(M)                   # conj(w_m), m in (-N, N)
    br[:n] = wc; bi[:n] = -ws; br[M - n + 1:] = wc[1:][::-1]; bi[M - n + 1:] = -ws[1:][::-1]
    Ar, Ai = fft(ar, ai); Br, Bi = fft(br, bi)
    Cr = Ar * Br - Ai * Bi; Ci = Ar * Bi + Ai * Br
    cr, ci = fft(Cr, Ci, inverse=True)
    sc = 1.0 / M
    cr = cr[:n] * sc; ci = ci[:n] * sc
    return wc * cr - ws * ci, wc * ci + ws * cr

# ---- IIR: one biquad, transposed direct form II, in double ----
def biquad(x, b0, b1, b2, a1, a2):
    out = np.empty(len(x)); z0 = z1 = 0.0
    for i, v in enumerate(np.asarray(x, np.float64).tolist()):
        y = b0 * v + z0
        z0 = b1 * v - a1 * y + z1
        z1 = b2 * v - a2 * y
        out[i] = y
    return out

def butter2(fc, high=False):
    K = sin1(PI * fc / S) / cos1(PI * fc / S)
    norm = 1.0 / (1.0 + SQRT2 * K + K * K)
    a1 = 2.0 * (K * K - 1.0) * norm; a2 = (1.0 - SQRT2 * K + K * K) * norm
    if high: return norm, -2.0 * norm, norm, a1, a2
    b0 = K * K * norm
    return b0, 2.0 * b0, b0, a1, a2

# ---- templates ----
def modal(r, rate, n):
    f0 = r.f64(); B = r.f64(); q = r.f64(); dbs = r.f64(); phb = r.get("hdr")
    s = r.get("hdr"); c = r.get("hdr"); npart = r.get("hdr")
    if not (0 <= s and 0 < c and s + c <= n and 0 <= phb <= 16 and 0 <= npart <= 100000): raise BadBank("attack")
    if not all(map(finite, (f0, B, q, dbs))): raise BadBank("modal values")
    xa = cum(r.get("att", s + c)).astype(np.float64) * q
    fks, qd, qf, mdb, mph = [], [], [], [], []
    k = 0
    for _ in range(npart):
        k += r.get("k"); J = r.get("J")
        if not (0 < k < 100000 and 0 < J <= 16): raise BadBank("partial")
        fk = k * f0 * dmath.sqrt(1.0 + B * k * k)
        for _ in range(J):
            fks.append(fk); qd.append(r.get("decay")); qf.append(r.get("dfreq")); mdb.append(r.get("mdb")); mph.append(r.get("mph"))
    y = np.zeros(n)
    if fks:
        fk = np.array(fks); qd = np.array(qd, np.float64); qf = np.array(qf, np.float64)
        d = dmath.exp_v(qd * 0.01) / rate
        w = TWO_PI * (fk + qf * 0.01) / rate
        mag = dmath.exp_v(np.array(mdb, np.float64) * (dbs * LN10_20))
        sp, cp = sincos(np.array(mph, np.float64) * (TWO_PI / (1 << phb)))
        ws_ = w * s; ws_ = ws_ - TWO_PI * np.floor(ws_ / TWO_PI)
        ss, cs = sincos(ws_)
        Ar = mag * cp; Ai = mag * sp
        Ar, Ai = Ar * cs - Ai * ss, Ar * ss + Ai * cs                  # za e^{i w s}
        e = dmath.exp_v(-d); sw, cw = sincos(w); pr = e * cw; pi_ = e * sw
        m = len(fk); Rr = np.empty((64, m)); Ri = np.empty((64, m)); Rr[0] = 1.0; Ri[0] = 0.0
        for j in range(1, 64):
            Rr[j] = Rr[j - 1] * pr - Ri[j - 1] * pi_; Ri[j] = Rr[j - 1] * pi_ + Ri[j - 1] * pr
        Pr = Rr[63] * pr - Ri[63] * pi_; Pi = Rr[63] * pi_ + Ri[63] * pr
        L = n - s; nb = (L + 63) // 64
        br = np.empty((nb, m)); bi = np.empty((nb, m)); br[0] = Ar; bi[0] = Ai
        for b in range(1, nb):
            br[b] = br[b - 1] * Pr - bi[b - 1] * Pi; bi[b] = br[b - 1] * Pi + bi[b - 1] * Pr
        for i in range(m):                                           # components in order
            v = (br[:, i:i + 1] * Rr[None, :, i] - bi[:, i:i + 1] * Ri[None, :, i]).ravel()[:L]
            y[s:] = y[s:] + v
    t = np.arange(n, dtype=np.float64)
    w = np.clip((t - s) / c, 0.0, 1.0)
    xp = np.zeros(n); xp[:s + c] = xa
    return (xp * (1.0 - w) + y * w).astype(np.float32)

def segment(r, N, rate, bands, dbs, phb, seed, env):
    """Lines and noise over N samples, periodic in N."""
    nl = r.get("hdr")
    if not (0 <= nl <= N // 2 + 1): raise BadBank("lines")
    bins = cum(r.get("bin", nl)); db = r.get("ldb", nl); ph = r.get("lph", nl)
    if nl and (bins[0] < 0 or bins[-1] > N // 2 or np.any(np.diff(bins) <= 0)): raise BadBank("bins")
    mag = dmath.exp_v(db.astype(np.float64) * (dbs * LN10_20))
    ps, pc = sincos(ph.astype(np.float64) * (TWO_PI / (1 << phb)))
    H = N // 2 + 1
    zr = np.zeros(H); zi = np.zeros(H); zr[bins] = mag * pc; zi[bins] = mag * ps
    free = np.ones(H, bool); free[bins] = False; free[0] = False
    # noise: per band a level, random phases from the segment's own generator
    qb = cum(r.get("nb", len(bands) - 1)).astype(np.float64)
    g = room.PCG64(seed, 0xda3e39cb94b95bdb)
    u = (g.raw_v(H) >> np.uint64(11)).astype(np.float64) * (1.0 / 9007199254740992.0)
    us, uc = sincos(u * TWO_PI)
    edge = [(int(f) * N + rate - 1) // rate for f in bands]
    amp = np.zeros(H)
    for i in range(len(bands) - 1):
        a, b = min(edge[i], H), min(edge[i + 1], H)
        if b > a: amp[a:b] = dmath.exp(qb[i] * LN10_20)
    amp = np.where(free, amp, 0.0)
    nr = amp * uc; ni = amp * us
    hr, hi = hermitian(zr, zi, N); gr, gi = hermitian(nr, ni, N)
    lines, noise = idft(hr - gi, hi + gr)                 # both real: lines + i noise in one transform
    if env:
        hop = r.get("hdr"); nf = r.get("hdr")
        if not (0 < hop and 0 < nf <= N // hop + 2): raise BadBank("envelope")
        qe = cum(r.get("ne", nf)).astype(np.float64)
        ge = dmath.exp_v(qe * LN10_20)
        noise = noise * interp(np.arange(N), np.arange(nf) * hop + hop // 2, ge)
    return lines + noise

def hermitian(hr, hi, N):
    zr = np.zeros(N); zi = np.zeros(N); H = len(hr)
    zr[:H] = hr; zi[:H] = hi; zi[0] = 0.0
    if N % 2 == 0: zi[N // 2] = 0.0
    top = (N - 1) // 2
    zr[N - top:] = hr[1:top + 1][::-1]; zi[N - top:] = -hi[1:top + 1][::-1]
    return zr, zi

def looped(r, rate, n, bands, seed):
    a = r.get("hdr"); b = r.get("hdr"); c = r.get("hdr"); dbs = r.f64(); phb = r.get("hdr")
    if not (0 < c and 0 <= a and a + c <= n and a < b and b - a >= c and b - a <= 16 * S and 0 <= phb <= 16 and finite(dbs)): raise BadBank("loop")
    head = segment(r, a + c, rate, bands, dbs, phb, seed, True)
    loop = segment(r, b - a, rate, bands, dbs, phb, seed + 1, False)
    L = b - a; t = np.arange(n, dtype=np.int64)
    y = loop[(t - a) % L]
    j = np.arange(c, dtype=np.float64)
    w = np.ones(a + c); w[a:] = 0.5 + 0.5 * sincos(PI * j / c)[1]
    y[:a + c] = head + y[:a + c] * (1.0 - w)
    return y.astype(np.float32)

# ---- the additive patches ----
def patch(r):
    p = dict(gain=r.f64(), tilt=r.f64(), extra=r.f64(), tau=r.f64(), decay=r.f64(), release=r.f64(),
             pm_depth=r.f64(), pm_rate=r.f64(), vref=r.f64(), vexp=r.f64(), part=r.f64())
    p["apow"] = r.get("hdr"); p["fade"] = r.get("hdr")
    nt = r.get("hdr")
    if not 0 < nt <= 8: raise BadBank("taps")
    p["taps"] = [r.f64() for _ in range(nt)]
    np_ = r.get("hdr")
    if not 0 <= np_ <= 16: raise BadBank("partials")
    p["partials"] = [(r.f64(), r.f64(), r.f64(), r.f64(), r.get("hdr")) for _ in range(np_)]
    return p

def check_patch(p):
    ok = all(finite(p[k]) for k in ("gain", "tilt", "extra", "tau", "decay", "release", "pm_depth", "pm_rate", "vref", "vexp", "part"))
    ok = ok and p["tau"] > 0 and p["vref"] > 0 and p["fade"] >= 0 and all(map(finite, p["taps"]))
    ok = ok and all(finite(a) and finite(b) and finite(c) and finite(d) and -1 <= e <= 1 for a, b, c, d, e in p["partials"])
    if not ok: raise BadBank("patch values")

def phasor(Ar, Ai, pr, pi_, n):
    """z_i = A p^i, i < n, in blocks of 64: z[64 b + j] = B_b R_j."""
    nb = (n + 63) // 64
    Rr = np.empty(64); Ri = np.empty(64); Rr[0] = 1.0; Ri[0] = 0.0
    for j in range(1, 64):
        Rr[j] = Rr[j - 1] * pr - Ri[j - 1] * pi_; Ri[j] = Rr[j - 1] * pi_ + Ri[j - 1] * pr
    Pr = Rr[63] * pr - Ri[63] * pi_; Pi = Rr[63] * pi_ + Ri[63] * pr
    Br = np.empty(nb); Bi = np.empty(nb); Br[0] = Ar; Bi[0] = Ai
    for b in range(1, nb):
        Br[b] = Br[b - 1] * Pr - Bi[b - 1] * Pi; Bi[b] = Br[b - 1] * Pi + Bi[b - 1] * Pr
    zr = (Br[:, None] * Rr[None, :] - Bi[:, None] * Ri[None, :]).ravel()[:n]
    zi = (Br[:, None] * Ri[None, :] + Bi[:, None] * Rr[None, :]).ravel()[:n]
    return zr, zi

def rphasor(A, p, n):
    """z_i = A p^i, i < n, real, in blocks of 64 as phasor."""
    R = np.empty(64); R[0] = 1.0
    for j in range(1, 64): R[j] = R[j - 1] * p
    P = R[63] * p; nb = (n + 63) // 64
    B = np.empty(nb); B[0] = A
    for b in range(1, nb): B[b] = B[b - 1] * P
    return (B[:, None] * R[None, :]).ravel()[:n]

def expcurve(xp, fp, n, scale):
    """exp(scale * the line through (xp, fp)) at 0 .. n-1, held flat outside; xp
    increasing integers. Each piece between two points is one real phasor from
    its first sample."""
    out = np.empty(n); xp = [int(x) for x in xp]; fp = [float(f) for f in fp]
    e = min(max(xp[0], 0), n); out[:e] = dmath.exp(scale * fp[0])
    for k in range(len(xp) - 1):
        a, b = max(xp[k], 0), min(xp[k + 1], n)
        if b <= a: continue
        slope = (fp[k + 1] - fp[k]) / float(xp[k + 1] - xp[k])
        A = dmath.exp(scale * (fp[k] + float(a - xp[k]) * slope))
        out[a:b] = rphasor(A, dmath.exp(scale * slope), b - a)
    a = min(max(xp[-1], 0), n); out[a:] = dmath.exp(scale * fp[-1])
    return out

def release_start(dur, length):
    """The first sample with i / 48000 - dur > 0 (length if none)."""
    i0 = dur * 48000.0
    i0 = int(np.floor(i0)) if i0 < 4e15 else length
    while i0 > 0 and (i0 - 1) / 48000.0 - dur > 0.0: i0 -= 1
    while i0 < length and not (i0 / 48000.0 - dur > 0.0): i0 += 1
    return min(i0, length)

def note(p, n, v, tap, dur, length):
    f = 440.0 * dmath.exp((n - 69) * LN2_12)
    pm_on = p["pm_depth"] != 0.0
    if pm_on:
        w = TWO_PI * p["pm_rate"] / 48000.0
        f2 = f - TWO_PI * np.floor(f / TWO_PI)
        zr, zi = phasor(cos1(f2), sin1(f2), cos1(w), sin1(w), length)
        sa, ca = sincos(zi * p["pm_depth"])
    x = np.zeros(length)
    for ratio, amp, ph0, dec, pm in p["partials"]:
        w = TWO_PI * (ratio * f) / 48000.0
        e = dmath.exp(-dec / 48000.0)
        zr, zi = phasor(amp * cos1(ph0), amp * sin1(ph0), e * cos1(w), e * sin1(w), length)
        s = zi if (pm == 0 or not pm_on) else zi * ca + pm * (zr * sa)
        x = x + s
    q, _ = phasor(1.0, 0.0, dmath.exp(-1.0 / (p["tau"] * 48000.0)), 0.0, length)
    a = 1.0 - q
    if p["apow"] == 2: a = a * a
    g, _ = phasor(1.0, 0.0, dmath.exp(-p["decay"] / 48000.0), 0.0, length)
    env = a * g
    i0 = release_start(dur, length)
    if i0 < length:
        r, _ = phasor(dmath.exp(-p["release"] * (i0 / 48000.0 - dur)), 0.0, dmath.exp(-p["release"] / 48000.0), 0.0, length - i0)
        env[i0:] = env[i0:] * r
    x = x * env * (p["gain"] * pow1(440.0 / f, p["tilt"]))
    m = min(p["fade"], length)
    if m > 1:
        j = np.arange(m, dtype=np.float64)
        x[length - m:] = x[length - m:] * (1.0 - j / (m - 1))
    return x * (p["taps"][tap] * pow1(v / p["vref"], p["vexp"]) * p["part"])

# ---- events ----
def play(tpl, pos):
    """Catmull-Rom between template samples; silence outside."""
    n = len(tpl); pos = np.where(pos >= -8.0, pos, -8.0); pos = np.where(pos > n + 8.0, n + 8.0, pos)
    i = np.floor(pos); f = pos - i; i = i.astype(np.int64); t = np.concatenate([np.zeros(2), tpl.astype(np.float64), np.zeros(3)])
    p0, p1, p2, p3 = (t[np.clip(i + k + 2, 0, n + 4)] for k in (-1, 0, 1, 2))
    out = p1 + 0.5 * f * (p2 - p0 + f * (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3 + f * (3.0 * (p1 - p2) + p3 - p0)))
    return np.where((i < -1) | (i > n), 0.0, out)

def sampled(r, tpls, info):
    k = r.get("key")
    if not 0 <= k < len(tpls): raise BadBank("key")
    tpl = tpls[k]; rate, a, b = info[k]
    length = r.get("hdr"); pk = r.get("hdr")
    if not (0 < length <= 60 * S and 0 <= pk <= length): raise BadBank("event length")
    r0 = r.f32("rate"); p0 = r.get("pos0") / 256.0
    if not (finite(r0) and finite(p0)): raise BadBank("event values")
    t = np.arange(length, dtype=np.float64)
    if pk == 0:
        pos = p0 + t * r0
    else:
        if pk < 2: raise BadBank("cents")
        qt = cum(r.get("pc.dt", pk)) * 96; qc = cum(r.get("pc.c", pk)).astype(np.float64) * 0.25
        if np.any(np.diff(qt) <= 0): raise BadBank("cents time")
        step = r0 * expcurve(qt, qc, length - 1, LN2_1200)
        pos = np.empty(length); pos[0] = p0; pos[1:] = p0 + np.cumsum(step)
    if b > a:
        L = float(b - a); fa = float(a); fb = float(b)
        d = pos - fb; m = d - np.floor(d / L) * L
        m = np.where(m < 0.0, m + L, np.where(m >= L, m - L, m))
        pos = np.where(pos >= fb, fa + m, pos)
    x = play(tpl, pos)
    if r.get("tone"):
        fc = r.get("tone") * 8.0; kk = r.get("tone") * 0.01
        if not 0 < fc < S / 2: raise BadBank("tone")
        c = butter2(fc)
        lo = biquad(x, *c); lo = biquad(lo[::-1], *c)[::-1]
        x = lo + (x - lo) * kk
    gn = r.get("g.n")
    if not 2 <= gn <= 1000000: raise BadBank("gain")
    gt = cum(r.get("g.dt", gn)) * 240; gd = cum(r.get("g.db", gn)).astype(np.float64) * 0.1
    if np.any(np.diff(gt) <= 0): raise BadBank("gain time")
    return x * expcurve(gt, gd, length, LN10_20)

# ---- pieces ----
def piece(r, tpls, info, patches, H):
    frames = r.get("hdr"); L = r.get("hdr"); loop = r.get("hdr"); roll = r.get("hdr")
    fin = r.get("hdr"); fout = r.get("hdr"); nev = r.get("hdr")
    rg = r.f64(); G = r.f64(); hp = r.f64()
    if not (0 < frames <= L <= 3600 * S and 0 <= roll < frames and fin >= 0 and fout >= 0 and fin + fout <= frames and nev >= 0): raise BadBank("piece")
    if not (finite(rg) and finite(G) and 0 < hp < S / 2): raise BadBank("piece values")
    dry_s = np.zeros(L); dry_a = np.zeros(L); frame = 0
    for e in range(nev):
        d = r.get("ev"); kind = r.get("ev")
        if e and d < 0: raise BadBank("event order")
        frame += d
        if not -3600 * S <= frame <= L: raise BadBank("frame")
        if kind == 0:
            x = sampled(r, tpls, info); dst = dry_s
        elif kind == 1:
            pi_, n, v, tap, dq, length = (r.get("syn") for _ in range(6))
            if not (0 <= pi_ < len(patches) and 0 <= n <= 127 and 1 <= v <= 127 and 0 <= tap < len(patches[pi_]["taps"]) and 0 < length <= 60 * S and dq >= 0): raise BadBank("note")
            x = note(patches[pi_], n, v, tap, dq / (16.0 * S), length); dst = dry_a
        else: raise BadBank("event kind")
        a = max(0, -frame); e = min(len(x), L - frame)
        if e > a: dst[frame + a:frame + e] = dst[frame + a:frame + e] + x[a:e]
    dry = biquad(dry_s, *butter2(hp, True)) + dry_a
    wet = np.zeros(L); cv = conv.Conv(H); B = conv.B
    for i in range(0, L, B):
        blk = np.zeros(B); seg = dry[i:i + B]; blk[:len(seg)] = seg
        o = cv.block(blk); wet[i:i + B] = o[:len(wet[i:i + B])]
    mono = dry + wet * rg
    if loop:
        for i in range(frames, L, frames):
            tail = mono[i:i + frames]; mono[:len(tail)] = mono[:len(tail)] + tail
    y = mono[:frames] * G
    y = np.concatenate([y[frames - roll:], y[:frames - roll]])
    if fin > 1: y[:fin] = y[:fin] * (np.arange(fin, dtype=np.float64) / (fin - 1))
    if fout > 1: y[frames - fout:] = y[frames - fout:] * (1.0 - np.arange(fout, dtype=np.float64) / (fout - 1))
    q = y * 32768.0
    q = (q + 6755399441055744.0) - 6755399441055744.0        # round half even
    q = np.where(q >= -32767.0, q, -32767.0)                 # and NaN
    return np.where(q > 32767.0, 32767.0, q).astype(np.int16)

def decode(data, which=None):
    """All pieces (or the one numbered `which`) as int16 arrays."""
    r = Reader(data)
    if r.get("hdr") != 1: raise BadBank("version")
    nt, npc, npt, nbands = (r.get("hdr") for _ in range(4))
    if not (0 <= nt <= 4096 and 0 <= npc <= 4096 and 0 <= npt <= 64 and 2 <= nbands <= 1024): raise BadBank("header")
    lengths = [r.get("hdr") for _ in range(npc)]
    bands = [int(b) for b in r.get("hdr", nbands)]
    if any(not 0 <= b <= 1000000 for b in bands) or any(y < x for x, y in zip(bands, bands[1:])): raise BadBank("bands")
    tpls, info = [], []
    for i in range(nt):
        kind, rate, n = r.get("hdr"), r.get("hdr"), r.get("hdr")
        if not (8000 <= rate <= 192000 and 0 < n <= 60 * rate): raise BadBank("template")
        if kind == 0: tpls.append(modal(r, rate, n)); info.append((rate, 0, 0))
        elif kind == 1:
            ra = r.i["hdr"]; tpls.append(looped(r, rate, n, bands, 2 * i + 1))
            a, b = int(r.v["hdr"][ra]), int(r.v["hdr"][ra + 1]); info.append((rate, a, b))
        else: raise BadBank("template kind")
    patches = [patch(r) for _ in range(npt)]
    for p in patches: check_patch(p)
    rl = r.get("hdr")
    if not 0 < rl <= 65536: raise BadBank("room")
    rec = bytes((r.get("room", rl) & 255).astype(np.uint8))
    try: H = room.build(room.parse(rec)).astype(np.float64) * (2.0 ** -30)
    except ValueError: raise BadBank("room record")
    if not 0 < len(H) <= conv.CV_MAX: raise BadBank("room length")
    out = []
    for j in range(npc):
        y = piece(r, tpls, info, patches, H)
        if len(y) != lengths[j]: raise BadBank("piece length")
        if which is None or which == j: out.append(y)
    return out
