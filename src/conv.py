"""Partitioned FFT convolution, as the C decoder runs it: double arithmetic in a
fixed order, spectra kept as float32 half-spectra. Vectorised over each stage,
so every element sees the same IEEE operations as C's loop."""
import numpy as np

N = 8192            # FFT size
B = N // 2          # block
CV_MAX = 128 * B    # the longest impulse response (conv.c's CV_PMAX blocks)

def _sin(x):   # |x| <= pi/4
    x2 = x * x; p = -1.0 / 1307674368000.0
    for c in (1.0 / 6227020800.0, -1.0 / 39916800.0, 1.0 / 362880.0, -1.0 / 5040.0, 1.0 / 120.0, -1.0 / 6.0):
        p = p * x2 + c
    return x * (1.0 + x2 * p)

def _cos(x):
    x2 = x * x; p = 1.0 / 20922789888000.0
    for c in (-1.0 / 87178291200.0, 1.0 / 479001600.0, -1.0 / 3628800.0, 1.0 / 40320.0, -1.0 / 720.0, 1.0 / 24.0, -0.5):
        p = p * x2 + c
    return 1.0 + x2 * p

def twiddles(n=N):
    """cos and sin of 2 pi k / n, k < n/2, by octant symmetry."""
    step = 6.283185307179586476925286766559 / n
    c = np.empty(n // 2); s = np.empty(n // 2)
    for k in range(n // 2):
        j = k if k <= n // 4 else n // 2 - k
        if j <= n // 8: cc, ss = _cos(j * step), _sin(j * step)
        else: m = n // 4 - j; cc, ss = _sin(m * step), _cos(m * step)
        c[k] = cc if k <= n // 4 else -cc; s[k] = ss
    return c, s

WC, WS = twiddles()
REV = np.array([int(format(i, f"0{N.bit_length() - 1}b")[::-1], 2) for i in range(N)])

def fft(re, im, inverse=False):
    """In place on copies; returns (re, im). Forward: e^{-i}."""
    re = re[REV].copy(); im = im[REV].copy()
    size = 2
    while size <= N:
        h = size // 2; step = N // size
        wr = WC[::step][:h]; wi = (WS[::step][:h] if inverse else -WS[::step][:h])
        r = re.reshape(-1, size); i = im.reshape(-1, size)
        br, bi = r[:, h:].copy(), i[:, h:].copy()
        tr = wr * br - wi * bi; ti = wr * bi + wi * br
        ar, ai = r[:, :h].copy(), i[:, :h].copy()
        r[:, :h] = ar + tr; i[:, :h] = ai + ti
        r[:, h:] = ar - tr; i[:, h:] = ai - ti
        size *= 2
    return re, im

def spectra(h):
    """Half spectra (float32) of each block of the impulse response, scaled 1/N."""
    P = (len(h) + B - 1) // B
    Hr = np.zeros((P, N // 2 + 1), np.float32); Hi = np.zeros_like(Hr)
    for p in range(P):
        x = np.zeros(N); seg = h[p * B:(p + 1) * B]; x[:len(seg)] = seg
        r, i = fft(x, np.zeros(N))
        Hr[p] = (r[:N // 2 + 1] * (1.0 / N)).astype(np.float32); Hi[p] = (i[:N // 2 + 1] * (1.0 / N)).astype(np.float32)
    return Hr, Hi

class Conv:
    def __init__(self, h):
        self.Hr, self.Hi = spectra(np.asarray(h, np.float64))
        P = len(self.Hr)
        self.Xr = np.zeros((P, N // 2 + 1), np.float32); self.Xi = np.zeros_like(self.Xr)
        self.tail = np.zeros(B); self.p = 0
    def block(self, x):
        """x: B doubles in; B doubles of x convolved with h out."""
        P = len(self.Hr)
        buf = np.zeros(N); buf[:B] = x
        r, i = fft(buf, np.zeros(N))
        self.p = (self.p - 1) % P
        self.Xr[self.p] = r[:N // 2 + 1].astype(np.float32); self.Xi[self.p] = i[:N // 2 + 1].astype(np.float32)
        yr = np.zeros(N // 2 + 1); yi = np.zeros(N // 2 + 1)
        for q in range(P):
            xr = self.Xr[(self.p + q) % P].astype(np.float64); xi = self.Xi[(self.p + q) % P].astype(np.float64)
            hr = self.Hr[q].astype(np.float64); hi = self.Hi[q].astype(np.float64)
            yr = yr + (xr * hr - xi * hi); yi = yi + (xr * hi + xi * hr)
        fr = np.concatenate([yr, yr[1:N // 2][::-1]]); fi = np.concatenate([yi, -yi[1:N // 2][::-1]])
        o, _ = fft(fr, fi, inverse=True)
        out = o[:B] + self.tail; self.tail = o[B:].copy()
        return out
